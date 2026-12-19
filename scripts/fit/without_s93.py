#!/usr/bin/env python3
"""Later-sector test of Table 2 without Sector 93, the deepest sector.

Same measurement, masks and 522 trial offsets as signif2.py (pw_bw03, fitted FFI timing), for Sectors 87-98 only.
The first entry repeats the S87-98 row of Table 2 as a control.
Needs the raw light curves (TIC_RAW). Usage: python scripts/fit/without_s93.py <workers> <output.json>
About a minute with 6 workers on a laptop.
"""
import json
import multiprocessing as mp
import sys

import numpy as np

import signif2

SUBSETS = {'S87-98': lambda s: s >= 87, 'S87-98 without S93': lambda s: (s >= 87) & (s != 93)}


def init():
    signif2.init('2min', 'pw_bw03', 'ffionly', '')
    signif2.G['d'] = {k: v for k, v in signif2.G['d'].items() if k >= 87}


def depths(offsets, masks):
    t, f, e, s = signif2.detrend_all(masks)
    return [{k: signif2.box_depth(t, f, 1 / e ** 2, *signif2.G['eph'][:2], off=o, sel=sel(s)) for k, sel in SUBSETS.items()}
            for o in offsets]


def group(offsets):
    return depths(offsets, [0.0, *offsets])


def main():
    init()
    measured = depths([0.0], [0.0, 0.5])[0]
    grid = np.linspace(0.12, 0.88, 600)
    groups = [grid[i::150] for i in range(150)]
    with mp.get_context('spawn').Pool(int(sys.argv[1]), initializer=init) as pool:
        rows = sum(pool.map(group, groups, chunksize=1), [])
    keep = np.abs(np.concatenate(groups) - 0.5) >= 0.05
    out = {}
    for k in SUBSETS:
        null = np.array([r[k][0] for r in rows])[keep] * 1e6
        depth, white = measured[k][0] * 1e6, measured[k][1] * 1e6
        out[k] = {'depth_ppm': round(depth, 1), 'white_err_ppm': round(white, 1), 'null_n': len(null),
                  'null_mean_ppm': round(float(null.mean()), 1), 'null_std_ppm': round(float(null.std()), 1),
                  'sigma_emp': round(float((depth - null.mean()) / null.std()), 2),
                  'sigma_emp_nomeansub': round(float(depth / null.std()), 2),
                  'n_null_at_least_as_deep': int((null >= depth).sum())}
    json.dump(out, open(sys.argv[2], 'w'), indent=1)


if __name__ == '__main__':
    main()
