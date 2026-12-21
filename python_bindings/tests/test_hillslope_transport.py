import unittest

import numpy as np
import pytest

import lsdtt3

pytestmark = [pytest.mark.unit]


class HillslopeTransportTest(unittest.TestCase):
    def setUp(self):
        self.meta = lsdtt3.RasterMeta.from_shape(21, 21, cell_size=5.0)
        rows, cols = np.indices((21, 21), dtype=np.float32)
        elevation = 80.0 - 0.1 * rows + 0.02 * (cols - 10.0) ** 2
        self.dem = lsdtt3.Raster.from_numpy(
            elevation, np.ones((21, 21), dtype=bool), self.meta
        )
        channel_data = np.zeros((21, 21), dtype=np.float32)
        channel_data[[0, -1], :] = 1.0
        self.channels = lsdtt3.Raster.from_numpy(
            channel_data, np.ones((21, 21), dtype=bool), self.meta
        )

    @pytest.mark.property
    def test_steady_state_keeps_channel_elevations_and_reports_convergence(self):
        """hillslope_steady_state (Roering) converges below its tolerance and leaves the
        channel rows (first and last) at their elevations.
        """
        result = lsdtt3.hillslope_steady_state(
            self.dem, self.channels, diffusivity=0.05, uplift_rate=4.0e-4,
            model="roering", boundary_conditions="nnnn", tolerance=1.0e-4,
            max_iterations=50000, n_threads=1,
        )
        initial = self.dem.to_numpy()
        solved = result.elevation.to_numpy()
        self.assertTrue(result.converged)
        self.assertLessEqual(result.final_residual, 1.0e-4)
        np.testing.assert_allclose(solved[[0, -1]], initial[[0, -1]])

    @pytest.mark.property
    def test_explicit_and_implicit_transport_keep_channels_fixed(self):
        """Explicit and implicit hillslope transport both leave the channel rows unchanged;
        the implicit solver reports at least one substep.
        """
        explicit = lsdtt3.hillslope_transport_explicit(
            self.dem, self.channels, 0.05, 10.0, boundary_conditions="nnnn", n_threads=1
        )
        implicit = lsdtt3.hillslope_transport_implicit(
            self.dem, self.channels, 10.0, diffusivity=0.05,
            boundary_conditions="nnnn", n_threads=1,
        )
        initial = self.dem.to_numpy()
        np.testing.assert_allclose(explicit.to_numpy()[[0, -1]], initial[[0, -1]])
        np.testing.assert_allclose(implicit.elevation.to_numpy()[[0, -1]], initial[[0, -1]])
        self.assertGreaterEqual(implicit.n_substeps, 1)

    @pytest.mark.negative
    def test_rejects_nonbinary_channels(self):
        """A channel raster with values other than 0 or 1 is refused."""
        bad = lsdtt3.Raster.from_numpy(
            np.full((21, 21), 2.0, dtype=np.float32),
            np.ones((21, 21), dtype=bool), self.meta,
        )
        with self.assertRaisesRegex(ValueError, "exactly 0 or 1"):
            lsdtt3.hillslope_transport_explicit(self.dem, bad, 0.05, 1.0)

    @pytest.mark.smoke
    def test_explicit_fv_transport_returns_conservative_diagnostics(self):
        """Explicit finite-volume hillslope transport completes, reports at least one substep and returns
        elevation at the DEM's shape.
        """
        result = lsdtt3.hillslope_transport_explicit_fv(
            self.dem, self.channels, 10.0, diffusivity=0.05,
            boundary_conditions="nnnn", n_threads=1,
        )
        self.assertTrue(result.completed, result.message)
        self.assertGreaterEqual(result.n_substeps, 1)
        self.assertEqual(result.elevation.shape, self.dem.shape)


if __name__ == "__main__":
    unittest.main()
