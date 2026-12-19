"""Repeat the split tests and the folded curve with the doubled timing range.

Run after finish.py, in the same directory. Usage: python wide.py <spoc dir> <results.json> <out.json>
"""
import json
import sys

import numpy as np

from diagnostics import diagnostics
from occult import STEP, profile
from windows import collect, read, residual

rows, spec = read(sys.argv[1]), json.load(open(sys.argv[2]))
spec['shape'] = spec['wide_timing']
fit, c = spec['shape']['fits']['full']['ld_regularized'], spec['controls']
w = collect(rows, spec['discovery_epoch_btjd'], spec['discovery_period_d'], c['half_window_h'], c['degree'], 0., True)
out = diagnostics(rows, w, spec)
vals = profile(*(fit[k] for k in ('k', 'b', 'u1', 'u2', 't14_min', 'period_d')), 1.)
x = w['x'] - fit['dt_min'] - fit['dp_s'] * w['n'] / 60
model = -np.interp(abs(x) / STEP, np.arange(len(vals)), vals, right=0.)
y = model + w['sigma'] * residual(w, (w['y'] - model) / w['sigma'])
weight, edges = 1 / w['sigma']**2, np.arange(-210, 211, 15)
precision = np.histogram(x, edges, weights=weight)[0]
out['figure'] = dict(time_h=((edges[:-1] + edges[1:]) / 120).tolist(),
                     flux_ppm=(np.histogram(x, edges, weights=weight * y)[0] / precision).tolist(),
                     conditional_error_ppm=(c['all']['scale'] / np.sqrt(precision)).tolist())
out['fit'] = fit
json.dump(out, open(sys.argv[3], 'w'), indent=1, default=float)
