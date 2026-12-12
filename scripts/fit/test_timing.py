"""Regression checks for the timing priors, archived draws and epoch resampling."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import eph_ffi
import fitlib
from common import ROOT

ARCHIVE = ROOT / 'data/fit'


class TimingTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.fit, self.boot, _, _, _, _ = eph_ffi.prepare_inputs(
            ARCHIVE, Path(directory.name), 'pw_bw03')
        self.result = json.loads((ARCHIVE / 'eph_ffionly.json').read_text())

    def test_archived_draws(self):
        fitlib.init_worker(self.fit)
        with np.load(ARCHIVE / 'chain_ffi_eph.npz') as chain:
            self.assertEqual(list(chain['names']), fitlib.NAMES)
            draws = chain['flat']
        self.assertEqual(len(draws), self.result['mcmc']['nsamples'])
        self.assertTrue(all(np.isfinite(fitlib.lnprob(x)) for x in draws))
        for key, values in zip(('P', 'T0'), draws.T):
            self.assertAlmostEqual(np.median(values), self.result[key])
            self.assertAlmostEqual(np.std(values), self.result['e' + key])

    def test_switching_models_and_resampling(self):
        # Exercise the cached path first in the same worker.
        with np.load(self.fit) as data:
            np.savez(self.fit.parent / 'narrow.npz', **{k: data[k] for k in data if k != 'ffi_timing'})
        fitlib.init_worker(self.fit.parent / 'narrow.npz')
        self.assertIn('in', fitlib.G)
        self.assertEqual(fitlib.G['timing_limits'], (1e-4, 0.02))
        free = ['P', 'T0', 'k', 'b', 'log10rho', 'f0']
        x0 = [self.result['posterior'][k]['med'] for k in free]
        eph_ffi.boot_init(self.boot, free, x0)
        self.assertEqual(fitlib.G['timing_limits'], (0.01, 0.1))
        self.assertNotIn('out_stats', fitlib.G)
        first = eph_ffi.boot_one(1000)
        loss = fitlib.negll(x0)
        second = eph_ffi.boot_one(1001)
        self.assertNotEqual(loss, fitlib.negll(x0))
        self.assertGreater(abs(first[0] - second[0]), 1e-8)
        self.assertGreater(abs(first[1] - second[1]), 1e-6)

    def test_bootstrap_archive(self):
        draws = np.load(ARCHIVE / 'boot_ffi_eph.npy')
        stats = self.result['bootstrap']
        self.assertEqual(len(draws), stats['n'])
        self.assertEqual(len(draws), stats['n_ok'])
        for key, values in zip(('eP', 'eT0'), draws.T):
            self.assertGreater(np.std(values), 0)
            self.assertAlmostEqual(np.std(values), stats[key], places=12)
        self.assertEqual(self.result['adopted'], 'mcmc')


if __name__ == '__main__':
    unittest.main()
