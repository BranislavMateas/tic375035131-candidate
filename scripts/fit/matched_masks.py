#!/usr/bin/env python3
"""Control scatter of Table 2 with one trial window at a time.

signif2.py masks the transit and up to four trial windows, which covers more of the cycle than the main measurement (transit
and phase 0.5). Here each of the 522 offsets is detrended on its own, so that both mask the same amount of data.
Needs the raw light curves (TIC_RAW). Usage: python scripts/fit/matched_masks.py <workers> <output.json> [methods]
About 25 minutes for pw_bw03 and 5 for bw05 with 8 workers on a laptop.
"""
import json
import multiprocessing as mp
import sys

import numpy as np

import signif2
from common import OUT


def one(offset):
    return signif2.run_group([offset])[0]


def main():
    workers, path, methods = int(sys.argv[1]), sys.argv[2], sys.argv[3:] or ['pw_bw03', 'bw05']
    offsets = np.linspace(0.12, 0.88, 600)
    offsets = offsets[np.abs(offsets - 0.5) >= 0.05]
    out = {}
    for method in methods:
        with mp.get_context('spawn').Pool(workers, signif2.init, ('2min', method, 'ffionly', '')) as pool:
            rows = pool.map(one, offsets, chunksize=2)
        table = json.load(open(f'{OUT}/signif_2min_{method}_ffionly_v2.json'))['null']
        out[method] = {'n_offsets': len(offsets)}
        for key in signif2.SUBSETS:
            null = np.array([r[key][0] for r in rows]) * 1e6
            depth = table[key]['depth_ppm']
            out[method][key] = {
                'depth_ppm': round(depth, 1), 'null_std_ppm': round(float(null.std()), 1), 'null_mean_ppm': round(float(null.mean()), 1),
                'null_max_ppm': round(float(null.max()), 1), 'sigma_emp': round(float((depth - null.mean()) / null.std()), 2),
                'n_null_at_least_as_deep': int((null >= depth).sum()),
                'table2_null_std_ppm': round(table[key]['null_std_ppm'], 1), 'table2_sigma_emp': round(table[key]['sigma_emp'], 2)}
    json.dump(out, open(path, 'w'), indent=1)


if __name__ == '__main__':
    main()
