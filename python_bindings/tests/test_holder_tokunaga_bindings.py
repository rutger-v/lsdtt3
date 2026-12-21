"""Bindings for the Hölder exponent and hypsometry, the spectral band fit,
routing on ArcMap D8 rasters and Tokunaga statistics.

Each binding calls the C++ routine the matching CLI calls; these tests check
the Python surface: argument handling, table shapes and the identities that
tie the tables together.
"""

import numpy as np
import pytest

import lsdtt3

pytestmark = [pytest.mark.unit]

ARCMAP_CODES = {0, 1, 2, 4, 8, 16, 32, 64, 128}


def _ocn(n=48, seed=3):
    meta = lsdtt3.RasterMeta.from_shape(n, n, cell_size=30.0, epsg_code=32631)
    return lsdtt3.synthetic_network(meta, outlet_mode="single_south", seed=seed)


def _noise(n=64):
    meta = lsdtt3.RasterMeta.from_shape(n, n, cell_size=30.0, epsg_code=32631)
    return lsdtt3.synthetic_noise(meta, kind="red", seed=5, stddev=20.0)


@pytest.mark.metamorphic
def test_ocn_receivers_round_trip_through_arcmap_d8():
    """Routing on the OCN's ArcMap D8 raster reproduces every OCN receiver."""
    net = _ocn()
    d8 = net.arcmap_d8_flow_direction.to_numpy()
    assert set(np.unique(d8).astype(int)) <= ARCMAP_CODES
    flow = lsdtt3.FlowInfo.from_arcmap_d8(net.elevation, net.arcmap_d8_flow_direction,
                                          boundary_conditions="nnnn")
    routed = flow.receiver
    ocn = net.receivers
    interior = d8 != 0
    np.testing.assert_array_equal(routed[interior], ocn[interior])
    assert flow.n_outlets == int((d8 == 0).sum())


@pytest.mark.negative
def test_arcmap_d8_rejects_bad_codes_and_grids():
    """A value that is not an ArcMap code, or a raster on another grid, raises."""
    net = _ocn()
    bad = net.arcmap_d8_flow_direction.to_numpy().copy()
    bad[10, 10] = 3
    meta = net.elevation.metadata
    with pytest.raises(ValueError, match="ArcMap D8 code"):
        lsdtt3.FlowInfo.from_arcmap_d8(net.elevation, lsdtt3.Raster.from_numpy(bad, np.ones(bad.shape, dtype="uint8"), meta), "nnnn")
    other = lsdtt3.RasterMeta.from_shape(40, 40, cell_size=30.0, epsg_code=32631)
    with pytest.raises(ValueError, match="grid"):
        lsdtt3.FlowInfo.from_arcmap_d8(
            net.elevation, lsdtt3.Raster.from_numpy(np.zeros((40, 40), dtype="float32"),
                                    np.ones((40, 40), dtype="uint8"), other), "nnnn")


@pytest.mark.property
@pytest.mark.negative
def test_tokunaga_tables_agree_with_the_channels():
    """Order counts, pair counts, T_ij and mean_t are recounted from the
    per-channel table; both fits are returned."""
    net = _ocn(64)
    flow = lsdtt3.FlowInfo.from_arcmap_d8(net.elevation, net.arcmap_d8_flow_direction, "nnnn")
    network = flow.channel_network(flow.channel_scope(threshold_contributing_pixels=5))
    t = network.tokunaga(net.elevation)
    ch = t["channels"]
    assert bool(ch["basin_complete"].all())   # closed edges: nothing truncated

    oc = t["order_counts"].set_index("order")
    by_order = ch.groupby("strahler_order").size()
    for order, n in by_order.items():
        assert oc.loc[order, "n_used"] == n

    side = ch[ch["side_tributary"]]
    pc = t["pair_counts"]
    for _, row in pc.iterrows():
        n_ij = int(((side["strahler_order"] == row["donor_order"])
                    & (side["receiver_order"] == row["receiver_order"])).sum())
        assert row["n_side_tributaries"] == n_ij
        assert row["n_receiving_channels"] == oc.loc[row["receiver_order"], "n_used"]
        assert row["t_ij"] == pytest.approx(n_ij / row["n_receiving_channels"])

    os_ = t["offset_stats"].set_index("offset")
    for k, grp in pc.groupby("offset"):
        assert os_.loc[k, "mean_t"] == pytest.approx(grp["t_ij"].mean())
        assert os_.loc[k, "pooled_t"] == pytest.approx(
            grp["n_side_tributaries"].sum() / grp["n_receiving_channels"].sum())

    assert list(t["fits"]["method"]) == ["ols", "poisson"]
    with pytest.raises(ValueError, match="grid shape"):
        network.tokunaga(_noise(40))


@pytest.mark.metamorphic
@pytest.mark.negative
def test_holder_metre_radii_match_the_pixel_defaults():
    """30 to 480 m on a 30 m grid gives the default pixel radii and the same alpha."""
    dem = _noise()
    by_pixels = lsdtt3.holder_exponent(dem, n_threads=1)
    by_metres = lsdtt3.holder_exponent(dem, min_window_radius_metres=30.0,
                                       max_window_radius_metres=480.0, n_threads=1)
    assert list(by_metres["window_radii_pixels"]) == [1, 2, 3, 4, 5, 7, 11, 16]
    np.testing.assert_array_equal(by_pixels["holder_exponent"].to_numpy(),
                                  by_metres["holder_exponent"].to_numpy())
    assert by_pixels["fit_r2"] is None and by_pixels["planar_mask"] is None
    with pytest.raises(ValueError):
        lsdtt3.holder_exponent(dem, min_window_radius_metres=30.0)


@pytest.mark.metamorphic
def test_basin_holder_hypsometry_of_the_whole_domain_matches_the_dem():
    """A single basin covering every cell gives the whole-DEM hypsometry."""
    net = _ocn(64)
    dem = net.elevation
    holder = lsdtt3.holder_exponent(dem, max_window_radius_pixels=8, n_window_scales=6,
                                    compute_planar_mask=True, n_threads=1)
    whole = lsdtt3.holder_hypsometry(dem, holder["holder_exponent"], n_threads=1)
    assert whole["valid"]
    assert len(whole["hyp_given_alpha"]) == whole["n_bands"]
    flow = lsdtt3.FlowInfo.from_arcmap_d8(dem, net.arcmap_d8_flow_direction, "nnnn")
    basins = flow.basins()
    table = basins.holder_hypsometry(dem, holder["holder_exponent"],
                                     planar_mask=holder["planar_mask"], n_threads=1)
    assert len(table) == 1
    row = table.iloc[0]
    assert row["holder_valid"] == 1
    assert row["holder_n_cells"] == whole["n_cells"]
    assert row["holder_I_hyp"] == whole["I_hyp"]
    assert row["holder_I_alpha"] == whole["I_alpha"]
    assert (row["holder_n_excluded_alpha_below_floor"] + row["holder_n_excluded_alpha_other"]
            == whole["n_excluded_alpha_nodata"])


@pytest.mark.property
@pytest.mark.negative
@pytest.mark.skipif(not lsdtt3.spectral_available(), reason="built without FFTW")
def test_spectral_band_fit():
    """The band fit returns beta with H and D_f derived from it; a reversed band raises."""
    result = lsdtt3.spectral_analysis(_noise(), n_background_iterations=2, seed=7, n_threads=1)
    assert result.sub_rollover_beta_source in {"sub_rollover_fit", "rollover_beta", "default_value"}
    fit = result.slope_in_wavelength_band(60.0, 1000.0)
    assert fit["n_bins"] >= 3
    assert fit["hurst_exponent"] == pytest.approx((fit["beta"] - 2.0) / 2.0)
    assert fit["fractal_dimension"] == pytest.approx(3.0 - fit["hurst_exponent"])
    with pytest.raises(ValueError):
        result.slope_in_wavelength_band(1000.0, 60.0)
