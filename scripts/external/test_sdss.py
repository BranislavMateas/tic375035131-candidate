"""Check the line measurement on artificial spectra."""
import unittest

import numpy as np

from sdss_lines import GRID, LINES, equivalent_width


class EquivalentWidthTest(unittest.TestCase):
    def test_recovers_lines_on_a_sloping_continuum(self):
        slope = 3 + (GRID - 6450) / 900
        for name, centre, strength in (("ha", 6564.6, -5.6), ("li", 6709.7, 0.5)):
            # FWHM of 3.5 Angstrom, the resolution of the BOSS spectra.
            line = strength * np.exp(-((GRID - centre) / 1.486) ** 2 / 2) / (1.486 * (2 * np.pi) ** 0.5)
            found, error = equivalent_width(GRID, slope * (1 - line), 0.03 * slope, name)
            self.assertLess(abs(found / strength - 1), 0.1)
            self.assertGreater(error, 0)

    def test_ignores_gaps_in_the_side_windows(self):
        flux = np.ones_like(GRID)
        flux[(GRID > LINES["na"][1][0][0]) & (GRID < 8165)] = np.nan
        self.assertAlmostEqual(equivalent_width(GRID, flux, flux, "na")[0], 0, places=9)


if __name__ == "__main__":
    unittest.main()
