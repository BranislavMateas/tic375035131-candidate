#!/usr/bin/env python3
"""Does masking the first two peaks create the 14.73-d search peak of TIC 375035131?

Its frequency is close to 1/P_rot - 4/P, which a rotation signal seen through the 3.96-d masks could produce. The search
statistic is computed near 14.73 d with and without the masks. Needs the binned FFI light curve described in the README.
Usage: python scripts/search/third_peak.py "$TIC_RAW/lc_ffi/375035131.npz" > data/search/third_peak.json
"""
import json
import sys
from pathlib import Path

import numpy as np

import search

ROOT = Path(__file__).resolve().parents[2]


def main():
    archive = json.loads((ROOT / 'data/search/tic375035131_peaks.json').read_text())
    radius, mass, peaks = archive['R'], archive['M'], archive['peaks']
    t, f, s, _ = search.prep(sys.argv[1], radius, mass)
    t, f, w, _ = search.tobins(t, f, s, 30)
    outside = lambda p: np.abs((t - p['t0'] + p['P'] / 2) % p['P'] - p['P'] / 2) >= p['dur_h'] / 24   # as in search.run
    period = search.period_grid(radius, mass, t[-1] - t[0])
    period = period[(period > 14) & (period < 15.5)]
    central = search.tdur(period, radius, mass)
    out = {'searched_snr': round(peaks[2]['snr'], 2)}
    for name, keep in (('both_masks', outside(peaks[0]) & outside(peaks[1])), ('no_mask', np.ones(len(t), bool)),
                       ('mask_3.96_d', outside(peaks[0])), ('mask_1.26_d', outside(peaks[1]))):
        snr = search.bls(t[keep] - t[0], f[keep], w[keep], period, np.array([0.4, 0.7, 1.0, 1.35]), central,
                         np.maximum(central / 3, 10 / 1440))[0]
        out[name] = {'best_period_d': round(float(period[snr.argmax()]), 4), 'snr': round(float(snr.max()), 2)}
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
