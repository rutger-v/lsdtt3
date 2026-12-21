"""Tests for the void-fill and link-check bindings: fill_raster_voids, the fill
options of fetch_dem (checked before any download) and run_source_link_check's
argument checks. Offline: no test here makes a network request.

Authors
-------
S. M. Mudd
"""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pytest
from pyproj import CRS

import lsdtt3

pytestmark = [pytest.mark.unit]

N = 40
CELL = 10.0
EPSG = 32630


def plane(n=N):
    """z = 100 + 0.5 x + 0.2 y (m) on an n x n grid, row 0 north."""
    rows, cols = np.mgrid[0:n, 0:n]
    return (100.0 + 0.5 * cols * CELL + 0.2 * (n - 1 - rows) * CELL).astype(np.float32)


def make_raster(data, mask):
    meta = lsdtt3.RasterMeta.from_shape(data.shape[0], data.shape[1], x_min=500000.0,
                                        y_min=6000000.0, cell_size=CELL, epsg_code=EPSG,
                                        crs_wkt=CRS.from_epsg(EPSG).to_wkt())
    return lsdtt3.Raster.from_numpy(data.astype(np.float32), mask.astype(bool), meta)


def interior_hole():
    mask = np.ones((N, N), dtype=bool)
    mask[15:25, 15:25] = False
    return mask


class FillRasterVoidsTest(unittest.TestCase):
    @pytest.mark.exact_solution
    def test_delta_surface_recovers_a_shifted_secondary(self):
        """A secondary equal to the primary plus 7 m: delta is -7 m everywhere, so the
        delta surface fill reproduces the primary in the hole (to float precision),
        every hole cell is code 2 and every other cell code 0.
        """
        truth = plane()
        mask = interior_hole()
        primary = make_raster(np.where(mask, truth, -9999.0), mask)
        secondary = make_raster(truth + 7.0, np.ones((N, N), dtype=bool))

        r = lsdtt3.fill_raster_voids(primary, secondary,
                                     nodata_fill_method_choice="delta_surface")

        filled = r.filled.to_numpy()
        self.assertTrue(r.filled.mask_numpy().all())
        np.testing.assert_array_equal(filled[mask], truth[mask])
        np.testing.assert_allclose(filled[~mask], truth[~mask], atol=1e-3)
        code = r.code.to_numpy()
        self.assertTrue((code[~mask] == 2).all())
        self.assertTrue((code[mask] == 0).all())
        self.assertEqual(r.n_void, 100)
        self.assertEqual(r.n_filled_secondary, 100)
        self.assertEqual(r.n_sea, 0)
        self.assertAlmostEqual(r.rim_delta_median, -7.0, places=3)
        self.assertAlmostEqual(r.filled_percent, 100.0)
        self.assertIn("LSDTT_NODATA_FILL_METHOD", r.provenance)

    @pytest.mark.exact_solution
    def test_laplacian_is_exact_on_a_plane(self):
        """A plane is harmonic, so the laplacian fill of an interior hole in it is the
        plane (within the solver tolerance); the hole is code 1. No secondary needed.
        """
        truth = plane()
        mask = interior_hole()
        primary = make_raster(np.where(mask, truth, -9999.0), mask)

        r = lsdtt3.fill_raster_voids(primary)

        np.testing.assert_allclose(r.filled.to_numpy()[~mask], truth[~mask], atol=1e-2)
        self.assertTrue((r.code.to_numpy()[~mask] == 1).all())
        self.assertEqual(r.n_filled_algorithmic, 100)

    @pytest.mark.exact_solution
    def test_the_sea_is_never_filled_and_low_land_is(self):
        """Scope all, an edge void across the first 6 columns. Where the secondary is
        within 0.5 m of 0 m (columns 0-2) the cells are sea (code 6, left nodata); where
        it is 5 m (columns 3-5) they are filled. Land at -50 m joined to the edge is
        filled by the about-0 m rule, and becomes sea only when
        nodata_fill_min_elevation is set above it.
        """
        truth = plane()
        mask = np.ones((N, N), dtype=bool)
        mask[:, 0:6] = False
        sec = truth.copy()
        sec[:, 0:3] = 0.1
        sec[:, 3:6] = 5.0
        primary = make_raster(np.where(mask, truth, -9999.0), mask)
        secondary = make_raster(sec, np.ones((N, N), dtype=bool))

        r = lsdtt3.fill_raster_voids(primary, secondary,
                                     nodata_fill_method_choice="delta_surface",
                                     nodata_fill_scope_choice="all")
        code = r.code.to_numpy()
        self.assertTrue((code[:, 0:3] == 6).all())
        self.assertTrue((code[:, 3:6] == 2).all())
        self.assertFalse(r.filled.mask_numpy()[:, 0:3].any())
        self.assertTrue(r.filled.mask_numpy()[:, 3:6].all())
        self.assertEqual(r.n_sea, 3 * N)

        low = sec.copy()
        low[:, 0:6] = -50.0
        secondary_low = make_raster(low, np.ones((N, N), dtype=bool))
        kept = lsdtt3.fill_raster_voids(primary, secondary_low,
                                        nodata_fill_method_choice="delta_surface",
                                        nodata_fill_scope_choice="all")
        self.assertEqual(kept.n_sea, 0)
        self.assertTrue(kept.filled.mask_numpy().all())
        removed = lsdtt3.fill_raster_voids(primary, secondary_low,
                                           nodata_fill_method_choice="delta_surface",
                                           nodata_fill_scope_choice="all",
                                           nodata_fill_min_elevation=-10.0)
        self.assertEqual(removed.n_sea, 6 * N)

    @pytest.mark.metamorphic
    def test_secondary_as_file_equals_secondary_as_raster(self):
        """The same secondary given as a Raster and as a GeoTIFF path gives the same
        fill.
        """
        truth = plane()
        mask = interior_hole()
        primary = make_raster(np.where(mask, truth, -9999.0), mask)
        sec = truth + 3.0 + 0.01 * np.sin(np.arange(N))[None, :]
        secondary = make_raster(sec, np.ones((N, N), dtype=bool))
        with TemporaryDirectory() as directory:
            path = Path(directory) / "secondary.tif"
            secondary.write(str(path), "gtiff")
            a = lsdtt3.fill_raster_voids(primary, secondary,
                                         nodata_fill_method_choice="delta_surface")
            b = lsdtt3.fill_raster_voids(primary, str(path),
                                         nodata_fill_method_choice="delta_surface")
        np.testing.assert_array_equal(a.filled.to_numpy(), b.filled.to_numpy())

    @pytest.mark.negative
    def test_options_that_cannot_work_are_refused(self):
        """delta_surface without a secondary, scope all with laplacian, an unknown
        method and a bad sea side are refused with ValueError.
        """
        mask = interior_hole()
        primary = make_raster(np.where(mask, plane(), -9999.0), mask)
        with self.assertRaisesRegex(ValueError, "secondary"):
            lsdtt3.fill_raster_voids(primary, nodata_fill_method_choice="delta_surface")
        with self.assertRaisesRegex(ValueError, "nodata_fill_scope_choice"):
            lsdtt3.fill_raster_voids(primary, primary, nodata_fill_scope_choice="all")
        with self.assertRaisesRegex(ValueError, "nodata_fill_method_choice"):
            lsdtt3.fill_raster_voids(primary, nodata_fill_method_choice="spline")
        with self.assertRaises(ValueError):
            lsdtt3.fill_raster_voids(primary, sea_mask_fname="x.gpkg",
                                     sea_mask_side_choice="upwards")


class FetchFillAndLinkCheckTest(unittest.TestCase):
    @pytest.mark.exact_solution
    def test_gem15_is_in_the_catalogue(self):
        """dem_sources lists gem15 with its terrain and surface models."""
        sources = {row["dem_source"]: row for row in lsdtt3.dem_sources()}
        self.assertIn("gem15", sources)
        self.assertEqual(sorted(sources["gem15"]["surface_models"]), ["dsm", "dtm"])

    @pytest.mark.negative
    def test_fetch_fill_options_are_checked_before_any_download(self):
        """fetch_dem refuses, before any request, a fill whose options cannot work
        (scope all with laplacian), an unknown secondary source and an unknown sea side.
        """
        box = (2.0, 48.0, 2.01, 48.01)
        with self.assertRaisesRegex(ValueError, "nodata_fill_scope_choice"):
            lsdtt3.fetch_dem(*box, run_fetched_nodata_fill=True,
                             nodata_fill_method_choice="laplacian")
        with self.assertRaisesRegex(ValueError, "source must be"):
            lsdtt3.fetch_dem(*box, run_fetched_nodata_fill=True,
                             nodata_fill_secondary_source="not-a-source")
        with self.assertRaises(ValueError):
            lsdtt3.fetch_dem(*box, run_fetched_nodata_fill=True,
                             sea_mask_fname="coast.gpkg", sea_mask_side_choice="upwards")

    @pytest.mark.negative
    def test_link_check_arguments(self):
        """run_source_link_check refuses an unknown tool, an unknown dem_source, and a
        dem_source with a tool other than fetch_raster, before any request.
        """
        with self.assertRaisesRegex(ValueError, "fetch_lithology"):
            lsdtt3.run_source_link_check("fetch_everything")
        with self.assertRaisesRegex(ValueError, "source must be"):
            lsdtt3.run_source_link_check("fetch_raster", dem_source="not-a-source")
        with self.assertRaisesRegex(ValueError, "fetch_raster"):
            lsdtt3.run_source_link_check("fetch_lithology", dem_source="cop30_aws")


if __name__ == "__main__":
    unittest.main()
