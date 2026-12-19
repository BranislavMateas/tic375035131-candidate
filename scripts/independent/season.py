"""Timing of the dip in each season at the final ephemeris of the independent fit.

Usage, in the directory with the other scripts: python season.py <spoc dir> <results.json> <out.json>
"""
import json
import sys

import numpy as np

from occult import arguments, evaluate, profile
from windows import SEASONS, collect, read

r = json.load(open(sys.argv[2]))
c, fit = r['controls'], r['wide_timing']['fits']['full']['ld_regularized']
w = collect(read(sys.argv[1]), r['discovery_epoch_btjd'], r['discovery_period_d'], c['half_window_h'], c['degree'], 0., True)
args, scale = arguments(w), c['all']['scale']
vals = profile(*(fit[k] for k in ('k', 'b', 'u1', 'u2', 't14_min', 'period_d')), 1.)
shift, out = np.arange(-60, 61, 5.), {}
for i, season in enumerate(SEASONS):
    u, v = np.array([evaluate(vals, fit['dt_min'] + d, fit['dp_s'], *args, i) for d in shift]).T
    gain = np.sign(u) * u**2 / v / scale**2
    j, zero = gain.argmax(), len(shift) // 2
    out[season] = dict(best_shift_min=shift[j], delta_chi2_best=gain[j], delta_chi2_on_time=gain[zero],
                       depth_on_time_ppm=fit['mid_depth_ppm'] * u[zero] / v[zero],
                       depth_err_ppm=fit['mid_depth_ppm'] * scale / np.sqrt(v[zero]))
json.dump(out, open(sys.argv[3], 'w'), indent=1, default=float)
