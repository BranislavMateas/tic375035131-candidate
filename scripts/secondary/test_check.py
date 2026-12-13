"""Small offline regression tests for the secondary-signal tables."""

import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import check


class SecondaryChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.data = Path(tmp.name) / "secondary"
        shutil.copytree(check.DATA, self.data)
        override = patch.object(check, "DATA", self.data)
        override.start()
        self.addCleanup(override.stop)

    def change(self, name, field, value):
        path = self.data / name
        rows = check.read(name)
        rows[0][field] = value
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    def test_bad_sector_coverage(self):
        self.change("sectors.csv", "sector", "2")
        with self.assertRaisesRegex(ValueError, "sector coverage"):
            check.photometry()

    def test_invalid_error_and_control(self):
        self.change("control_depths.csv", "late_ppm", "nan")
        with self.assertRaisesRegex(ValueError, "control depths"):
            check.photometry()
        self.change("sectors.csv", "masked_white", "0")
        with self.assertRaisesRegex(ValueError, "white-noise error"):
            check.photometry()

    def test_missing_ffi_depth(self):
        self.change("sectors.csv", "ffi", "")
        with self.assertRaisesRegex(ValueError, "FFI coverage"):
            check.photometry()

    def test_aperture_inputs(self):
        self.change("aperture_controls.csv", "qlp_tica_2.5_bw05_short", "nan")
        with self.assertRaisesRegex(ValueError, "Invalid control depths"):
            check.apertures("", check.OWN_CADENCES)
        self.change("apertures_common.csv", "sector", "28")
        with self.assertRaisesRegex(ValueError, "Unexpected coverage"):
            check.apertures("_common", check.COMMON_FRAMES)

    def test_qlp_aperture_coverage(self):
        self.change("qlp_apertures.csv", "sector", "2")
        with self.assertRaisesRegex(ValueError, "aperture coverage"):
            check.qlp_apertures()

    def test_centroid_weighting(self):
        result = check.weighted_by_centroids()
        self.assertLess(result["TIC_375035131"]["nfpp_below"], 1e-9)
        self.assertLess(result["TIC_199547573"]["sensitivity_delta_chi2"]["nfpp"], 1e-4)

    def test_mislabelled_scenario_with_unchanged_total(self):
        self.change("field/motion_1.csv", "scenario", "EB")
        with self.assertRaisesRegex(ValueError, "model scenario"):
            check.field()

    def test_inconsistent_centroid_fit(self):
        self.change("prf375.csv", "chi2", "0")
        with self.assertRaises(AssertionError):
            check.centroids("prf375.csv")

    def test_duplicate_star_link(self):
        path = self.data / "field/scene.json"
        stars = json.loads(path.read_text())
        (duplicate,) = (r for r in stars if r["disposition"] == "DUPLICATE")
        duplicate["duplicate_id"] = 1201274035
        path.write_text(json.dumps(stars))
        with self.assertRaisesRegex(ValueError, "split TIC source"):
            check.field()


if __name__ == "__main__":
    unittest.main()
