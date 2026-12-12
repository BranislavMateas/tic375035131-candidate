import tempfile
import unittest
from pathlib import Path

from astropy.io import fits

from cutouts import find_target_cutout


class CutoutTests(unittest.TestCase):
    def test_select_by_coordinates_and_sector(self):
        with tempfile.TemporaryDirectory() as directory:
            def write(name, ra, sector=13):
                path = Path(directory) / f'tess-s0013-{name}_22x22_astrocut.fits'
                header = fits.Header({'RA_OBJ': ra, 'DEC_OBJ': -62.5606, 'SECTOR': sector})
                fits.PrimaryHDU(header=header).writeto(path)
                return path

            write('other', 99.66)
            write('wrong_sector', 99.64722, 39)
            with self.assertRaises(ValueError):
                find_target_cutout(directory, 13)
            target = write('target', 99.64722)
            self.assertEqual(find_target_cutout(directory, 13), target)
            write('duplicate', 99.64722)
            with self.assertRaises(ValueError):
                find_target_cutout(directory, 13)


if __name__ == '__main__':
    unittest.main()
