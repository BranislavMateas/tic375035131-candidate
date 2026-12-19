#!/usr/bin/env python3
"""Centroid test with one constant eclipse depth per source.

Offline. Usage: python scripts/pix/constant_depth.py > data/pix/constant_depth.json
centroid.py gives every source the same PDCSAP depth. A constant eclipse on a neighbour instead changes the PDCSAP depth
from sector to sector with the neighbour's share of the aperture flux. Here the eclipse depth of each source is fitted to the
41 sector depths, and its centroid shifts follow from the same depth. The joint fit lets the depth balance both data sets.
The depth errors are scaled to the scatter between sectors. The depth of a source is common to all sectors, so its error
moves all predicted shifts together; the values "with_depth_error" add that term to the covariance of the 82 shifts.
data/pix/centroid_predictions.csv holds the measured shifts, their covariance and the shifts centroid.py predicts (mas).
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

DATA = Path(__file__).resolve().parents[2] / 'data'
TARGET = '375035131'
SOURCES = (TARGET, '375035134', '375035130', '375035137')


def table(name):
    rows = list(csv.DictReader((DATA / name).open()))
    return rows, lambda key: np.array([float(r[key]) for r in rows])


def sigma(chi2, n=82):
    return round(float(stats.norm.isf(stats.chi2.sf(chi2, n) / 2)), 1)


def main():
    _, shift = table('pix/centroid_predictions.csv')
    _, sector = table('pix/centroid_sectors.csv')
    assert (shift('sector') == sector('sector')).all()
    depth, error, crowd, common = (sector(k) for k in ('depth_win', 'depth_win_err', 'crowdsap', 'Dsap'))
    share = {(r['tic'], int(r['sector'])): float(r['prf_share']) for r in table('external/aperture_shares.csv')[0]}
    seen = np.c_[shift('obs_ra'), shift('obs_dec')]
    inverse = np.linalg.inv(np.moveaxis(np.array([[shift('var_ra'), shift('cov')], [shift('cov'), shift('var_dec')]]), 2, 0))

    def centroid(tic, dips):
        """Chi-squared of the shifts if the aperture flux drops by `dips` in each sector."""
        pred = np.c_[shift(f'{tic}_ra'), shift(f'{tic}_dec')] * (dips / (1 - dips) / (common / (1 - common)))[:, None]
        return float(np.einsum('ni,nij,nj->', seen - pred, inverse, seen - pred))

    block = np.zeros((2 * len(depth), 2 * len(depth)))
    for i, inv in enumerate(inverse):
        block[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.linalg.inv(inv)

    def with_depth_error(tic, gain, e, variance):
        """Chi-squared of the shifts if the eclipse depth `e` has its own variance (linear propagation)."""
        def pred(x):
            dips = x * gain * crowd
            return (np.c_[shift(f'{tic}_ra'), shift(f'{tic}_dec')] * (dips / (1 - dips) / (common / (1 - common)))[:, None]).ravel()
        slope = (pred(e * 1.001) - pred(e * 0.999)) / (0.002 * e)
        rest = seen.ravel() - pred(e)
        return float(rest @ np.linalg.solve(block + variance * np.outer(slope, slope), rest))

    weight = 1 / error ** 2
    # The sector depths scatter more than white noise allows. Their errors are scaled so that the target fits.
    mean = (weight * depth).sum() / weight.sum()
    scale2 = (weight * (depth - mean) ** 2).sum() / (len(depth) - 1)
    out, least = {}, {}
    for tic in SOURCES:
        gain = np.ones(len(depth)) if tic == TARGET else np.array([share[tic, int(s)] for s in sector('sector')]) / crowd
        photometry = lambda e: float((weight * (depth - e * gain) ** 2).sum() / scale2)
        fit = (weight * gain * depth).sum() / (weight * gain ** 2).sum()
        grid = np.linspace(0, 2 * fit, 4001)
        total = np.array([centroid(tic, e * gain * crowd) + photometry(e) for e in grid])
        best, least[tic] = grid[total.argmin()], total.min()
        one = with_depth_error(tic, np.ones(len(depth)), mean, scale2 / weight.sum())
        own = with_depth_error(tic, gain, fit, scale2 / (weight * gain ** 2).sum())
        out[tic] = {'eclipse_depth_pct': round(100 * fit, 3), 'chi2_common_depth': round(centroid(tic, common), 1),
                    'chi2_constant_eclipse': round(centroid(tic, fit * gain * crowd), 1),
                    'sigma_constant_eclipse': sigma(centroid(tic, fit * gain * crowd)),
                    'sigma_common_with_depth_error': sigma(one), 'chi2_constant_with_depth_error': round(own, 1),
                    'sigma_constant_with_depth_error': sigma(own),
                    'chi2_photometry_scaled': round(photometry(fit), 1),
                    'joint_eclipse_depth_pct': round(100 * best, 3), 'joint_chi2': round(float(total.min()), 1)}
    for tic in SOURCES[1:]:
        out[tic]['joint_dchi2_vs_target'] = round(float(least[tic] - least[TARGET]), 1)
    print(json.dumps({'n_centroid': 2 * len(depth), 'n_depths': len(depth), 'depth_error_scale': round(float(scale2 ** .5), 2),
                      'sources': out}, indent=1))


if __name__ == '__main__':
    main()
