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
        main = result["TIC_375035131"]
        self.assertEqual((main["grouped_runs"], main["total_only_runs"]), (16, 30))
        self.assertAlmostEqual(main["eight_models"]["nfpp_upper_bound"], 1.832e-10, delta=1e-13)
        cases = sorted(main["combined"].values(), key=lambda case: case["nfpp_upper_bound"])
        self.assertEqual([case["error_factor_for_nfpp_0p1_percent"] for case in cases], [1.437, 1.414])
        self.assertLess(cases[-1]["nfpp_upper_bound"], 1e-6)
        other = result["TIC_199547573"]
        self.assertEqual(other["sensitivity_delta_chi2"]["nfpp"], 4.44e-5)
        self.assertEqual(other["shallow_intrinsic_delta_chi2"]["nfpp"], 1.20e-4)

    def test_shallow_depth_models(self):
        fit = check.centroids("prf199.csv", 503.359)
        for key in ("fixed_intrinsic_delta_chi2", "sensitivity_delta_chi2", "shallow_intrinsic_delta_chi2"):
            self.assertEqual(set(fit[key]), set(fit["delta_chi2"]))
        self.assertEqual(min(fit["fixed_intrinsic_delta_chi2"].values()), 20.059)
        self.assertEqual(min(fit["sensitivity_delta_chi2"].values()), 13.401)
        self.assertEqual(min(fit["shallow_intrinsic_delta_chi2"].values()), 7.948)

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
