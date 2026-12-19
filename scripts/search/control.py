#!/usr/bin/env python3
"""Does the noise of TIC 375035131 alone produce peaks as strong as the 3.96-d one?

Tests both survey cuts in the first search pass on the detrended light curve (a) as observed, (b) turned upside down and
(c) in which the 3.96-d events are removed and the flux of every sector is rolled by a random number of samples. The roll
keeps the flux distribution and most short-term correlation within a sector and breaks the phase between sectors. Periodic
power within sectors, the time gaps and the holes of the removed events remain. "Passes" means that any period meets both
cuts, not only the strongest peak. This covers one star and gives no false-alarm rate of the survey. The counts against the
observed SDE use values rounded to 0.01.
Needs the binned FFI light curve described in the README.
Usage: python scripts/search/control.py "$TIC_RAW/lc_ffi/375035131.npz" <scrambles> <workers> > data/search/control.json
"""
import json
import multiprocessing as mp
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

import search

ROOT = Path(__file__).resolve().parents[2]
D = {}


def init(path):
    archive = json.loads((ROOT / 'data/search/tic375035131_peaks.json').read_text())
    D.update(R=archive['R'], M=archive['M'], peak=archive['peaks'][0])
    D['t'], D['f'], D['s'], _ = search.prep(path, D['R'], D['M'])


def first_peak(t, f, s):
    """Strongest peak as in search.run, and whether any period passes both survey cuts."""
    tb, fb, w, _ = search.tobins(t, f, s, 30)
    period = search.period_grid(D['R'], D['M'], tb[-1] - tb[0])
    central = search.tdur(period, D['R'], D['M'])
    snr = search.bls(tb - tb[0], fb, w, period, np.array([0.4, 0.7, 1.0, 1.35]), central, np.maximum(central / 3, 10 / 1440))[0]
    k = min(2001, len(snr) // 10 * 2 + 1)
    dev = snr - median_filter(snr, k, mode='nearest')
    mad = median_filter(np.abs(dev), k, mode='nearest') * 1.4826
    sde = dev / np.maximum(mad, 0.5 * 1.4826 * np.median(np.abs(dev)))
    valid = (period > 0.52) & (period < 38.5)
    i = int(np.argmax(np.where(valid, sde, -1e9)))
    return {'P_d': round(float(period[i]), 4), 'sde': round(float(sde[i]), 2), 'snr': round(float(snr[i]), 2),
            'passes_both_cuts': bool((valid & (sde >= 10) & (snr >= 9)).any())}


def run(job):
    t, f, s = D['t'], D['f'], D['s']
    if job == 'observed':
        return first_peak(t, f, s)
    if job == 'inverted':
        return first_peak(t, -f, s)
    p = D['peak']
    keep = np.abs((t - p['t0'] + p['P'] / 2) % p['P'] - p['P'] / 2) > 1.5 * 2.27 / 24
    t, f, s = t[keep], f[keep].copy(), s[keep]
    rng = np.random.default_rng(job)
    for sector in np.unique(s):
        m = s == sector
        f[m] = np.roll(f[m], int(rng.integers(m.sum())))
    return first_peak(t, f, s)


def main():
    path, scrambles, workers = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    with mp.get_context('spawn').Pool(workers, init, (path,)) as pool:
        rows = pool.map(run, ['observed', 'inverted'] + list(range(1, scrambles + 1)), chunksize=1)
    rest = rows[2:]
    sde, snr = (np.array([r[k] for r in rest]) for k in ('sde', 'snr'))
    print(json.dumps({'observed': rows[0], 'inverted': rows[1], 'n_scrambled': scrambles,
                      'scrambled_passing_both_cuts': sum(r['passes_both_cuts'] for r in rest),
                      'scrambled_top_sde_at_least_observed': int((sde >= rows[0]['sde']).sum()),
                      'scrambled_top_sde_median_max': [float(np.median(sde)), float(sde.max())],
                      'scrambled_top_snr_median_max': [float(np.median(snr)), float(snr.max())], 'scrambled': rest}, indent=1))


if __name__ == '__main__':
    main()
