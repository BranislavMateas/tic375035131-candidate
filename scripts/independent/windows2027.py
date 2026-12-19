#!/usr/bin/env python3
"""Predicted 2027 mid-transit times of the independent fit relative to Table 4 of the paper.

Offline. Usage: python scripts/independent/windows2027.py > data/independent/windows2027.json
The archived quantiles give the epoch of minimum covariance, so period and epoch are drawn
independently there, each from a split normal distribution.
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CYCLES = {'2027-01-13': 469, '2027-01-21': 471, '2027-03-06': 482, '2027-03-10': 483, '2027-12-29': 557}


def draw(rng, q, n=400_000):
    z = rng.normal(size=n)
    return q[1] + np.where(z > 0, z * (q[2] - q[1]), z * (q[1] - q[0]))


def main():
    rng = np.random.default_rng(20270113)
    fit = json.loads((ROOT / 'data/independent/results.json').read_text())['wide_timing']['log_rho']['full']
    post = np.load(ROOT / 'data/fit/post_2min_pw_bw03_all_null_ng.npz')
    p4, t4 = np.median(post['P']), np.median(post['T0'])
    t0 = draw(rng, np.array(fit['t0_bjd_tdb']) - 2457000)
    period = draw(rng, fit['period_d'])
    out = {}
    for date, n in CYCLES.items():
        ref = t4 + n * p4
        m = np.round((ref - np.median(t0)) / np.median(period))
        new = 1440 * (t0 + m * period - ref)
        own = 1440 * (post['T0'] + n * post['P'] - ref)
        out[date] = {'independent_minus_table4_min_q16_50_84': [round(float(v), 1) for v in np.percentile(new, [16, 50, 84])],
                     'table4_own_min_q16_50_84': [round(float(v), 1) for v in np.percentile(own, [16, 50, 84])],
                     'table4_sd_min': round(float(own.std()), 1)}
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
