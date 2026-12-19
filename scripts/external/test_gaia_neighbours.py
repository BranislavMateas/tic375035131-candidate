"""Checks of the Gaia neighbour test. Run from the repository root."""
import csv
import unittest

import numpy as np

import gaia_neighbours as g


class GaiaNeighbours(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = list(csv.DictReader((g.DATA / 'dr4_epoch_photometry.csv').open()))
        cls.shares = list(csv.DictReader((g.DATA / 'aperture_shares.csv').open()))

    def test_time_scale(self):
        # TDB runs behind TCB by about 1.55e-8 per unit time since 1977, about 19 s in 2016.
        lag = (2455197.5 + 2271.5 - g.tdb(2271.5)) * 86400
        self.assertAlmostEqual(lag, 1.550519768e-8 * (2457469.0 - 2443144.5003725) * 86400, delta=0.01)

    def test_one_event_of_each_parity(self):
        for tic in g.NEIGHBOURS:
            s = g.series(self.rows, tic, 'g')
            self.assertEqual(sorted(s['cycle'][s['inside']] % 2), [0, 1])

    def test_lower_limit_is_below_prf_depth(self):
        for tic in g.NEIGHBOURS:
            need = g.required(self.shares, tic)
            self.assertLess(need['all_light'], need['prf'])

    def test_required_fade_reproduces_tess_depth(self):
        # Give TIC 375035130 the required eclipse and predict the crowding-corrected TESS depth.
        eps = g.required(self.shares, '375035130')['prf']
        mine = [r for r in self.shares if r['tic'] == '375035130']
        dip = np.mean([eps * float(r['prf_share']) / float(r['crowdsap']) for r in mine])
        self.assertAlmostEqual(dip, g.DEPTH, places=9)

    def test_shapes_give_the_same_tess_depth(self):
        # The mean over the box, averaged over both parities, must equal the flat depth.
        t = np.linspace(-g.BOX_H / 2, g.BOX_H / 2, 200001)
        for shape in g.SHAPES:
            self.assertAlmostEqual(g.relative_fade(t, shape, False).mean(), 1, places=4)
            self.assertAlmostEqual((g.relative_fade(t, shape, True).mean() + 0) / 2, 1, places=4)

    def test_injected_eclipse_is_consistent(self):
        # A star that does fade by the required amount must not be rejected.
        s = g.series(self.rows, '375035130', 'g')
        fade = g.required(self.shares, '375035130')['prf'] * g.relative_fade(s['hours'][s['inside']], 'v', False)
        sd = s['rel'][s['out']].std(ddof=1)
        self.assertAlmostEqual(g.rejection(-fade, fade, sd), 0, places=9)
        self.assertGreater(g.rejection(np.zeros(2), fade, sd), 5)


if __name__ == '__main__':
    unittest.main()
