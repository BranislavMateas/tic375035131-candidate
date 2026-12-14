"""Check the line measurement on artificial spectra."""
import unittest
from unittest.mock import patch

import numpy as np

from check import companion_limit
from sdss_lines import GRID, LINES, equivalent_width, load


class EquivalentWidthTest(unittest.TestCase):
    def test_interpolated_pixel_errors_and_gaps(self):
        pixels = {"LOGLAM": np.log10([6500., 6502., 6504., 6506.]),
                  "FLUX": np.array([3., 5., 7., 9.]), "IVAR": np.array([1., 0.25, 0., 1.])}
        with patch("astropy.io.fits.getdata", return_value=pixels), \
                patch("sdss_lines.GRID", np.array([6501., 6504.])):
            flux, sigma, _ = load("synthetic.fits", 0)
        np.testing.assert_allclose(flux, [4., np.nan])
        np.testing.assert_allclose(sigma, [np.hypot(0.5, 1.), np.nan])

    def test_recovers_lines_on_a_sloping_continuum(self):
        slope = 3 + (GRID - 6450) / 900
        for name, centre, strength in (("ha", 6564.6, -5.6), ("li", 6709.7, 0.5)):
            # FWHM of 3.5 Angstrom, the resolution of the BOSS spectra.
            line = strength * np.exp(-((GRID - centre) / 1.486) ** 2 / 2) / (1.486 * (2 * np.pi) ** 0.5)
            self.assertLess(abs(equivalent_width(GRID, slope * (1 - line), name) / strength - 1), 0.1)

    def test_ignores_gaps_in_the_side_windows(self):
        flux = np.ones_like(GRID)
        flux[(GRID > LINES["na"][1][0][0]) & (GRID < 8165)] = np.nan
        self.assertAlmostEqual(equivalent_width(GRID, flux, "na"), 0, places=9)

    def test_scatter_includes_the_continuum(self):
        noisy = 1 + 0.03 * np.random.default_rng(1).standard_normal((4000, len(GRID)))
        line = (GRID > LINES["na"][0][0]) & (GRID < LINES["na"][0][1])
        alone = 0.03 * np.sqrt((np.gradient(GRID)[line] ** 2).sum())
        self.assertGreater(equivalent_width(GRID, noisy, "na").std(), 1.2 * alone)

    def test_companion_limit_handles_270_deg_pole(self):
        times = np.array([2458617.7568, 2458618.7556])
        val = companion_limit(times, 3.105, 5.286892, 2459813.5540, 0.397, 0.15, [270.0])
        self.assertTrue(val is None or np.isfinite(val))


if __name__ == "__main__":
    unittest.main()
