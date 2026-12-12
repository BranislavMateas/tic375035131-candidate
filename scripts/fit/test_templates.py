"""Regression tests for the two predictions plotted in Figure 4b."""
import json
import unittest

import numpy as np

from common import ROOT
from oos import template_index


class TemplateTests(unittest.TestCase):
    def test_select_geometry_even_when_unrestricted_maximum_moves(self):
        z = dict(b=np.array([0.3, 0.9, 0.95]), k=np.full(3, 0.1),
                 lnp=np.array([3., 1., 2.]))
        self.assertEqual(template_index(z, 'grazing'), 2)
        self.assertEqual(template_index(z, 'nongrazing'), 0)
        z['lnp'][2] = np.nan
        self.assertEqual(template_index(z, 'grazing'), 1)
        z['lnp'][1] = -np.inf
        with self.assertRaises(ValueError):
            template_index(z, 'grazing')
        with self.assertRaises(ValueError):
            template_index(z, 'other')

    def test_match_archived_early_templates(self):
        archive = ROOT / 'data/fit'
        with np.load(archive / 'post_2min_pw_bw03_S1-69_null.npz') as z:
            for geometry, suffix in [('grazing', 'map'), ('nongrazing', 'nongrazing')]:
                saved = json.loads((archive / f'oos_pw_bw03_{suffix}.json').read_text())
                index = template_index(z, geometry)
                for key in ('lnp', 'k', 'b', 'log10rho', 'q1', 'q2'):
                    self.assertAlmostEqual(z[key][index], saved['template'][key])


if __name__ == '__main__':
    unittest.main()
