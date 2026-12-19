"""Later-sector depth at several ephemerides with the local-quadratic estimator.

Written after unblinding. Usage: python later.py <spoc dir> <out.json>
Ephemerides: the original full-frame-image search, the full-frame-image timing fit
(Sectors 1-69), the all-sector two-minute fit and this code's own search (1-69).
"""
import json, sys
import numpy as np
from scipy.optimize import minimize
from windows import read, boxes, collect, project_norm, locate, MIN, SEC, SEED

REF = 2457000.
EPH = {'original_search_S1-69': (2458328.724249-REF, 3.962088279),
       'ffi_timing_fit_S1-69': (2459160.7757-REF, 3.962035),
       'all_sector_fit': (2459560.94480-REF, 3.9620626),
       'this_code_S1-69': (2600.5589485377404, 3.9619633279017026)}
rows = read(sys.argv[1]); out = {}
rng = np.random.default_rng(SEED)
for name, (t0, p) in EPH.items():
    t0 = t0 + round((2600-t0)/p)*p
    off = rng.uniform(.4, p-.4, 1025); off[0] = 0
    off = np.stack([off]*2, 1)               # controls keep the period, shift the phase
    res = {}
    for key, pair in zip(['all', '87-98'], boxes(rows, t0, p, 4, 2, off)):
        u, v = pair.T; d = u/v; s = np.std(d[1:])
        res[key] = dict(depth_ppm=d[0], white_ppm=1/np.sqrt(v[0]), control_std_ppm=s, control_mean_ppm=d[1:].mean(),
                        sigma_emp=(d[0]-d[1:].mean())/s, n_controls_at_least_as_deep=int((d[1:] >= d[0]).sum()), n_controls=1024)
    n = round((4000-t0)/p); res['predicted_minus_all_sector_fit_min_at_btjd_4000'] = None
    out[name] = (t0, p, res)
a0, ap, _ = out['all_sector_fit']
for name, (t0, p, res) in out.items():
    t = t0+round((4000-t0)/p)*p; res['predicted_minus_all_sector_fit_min_at_btjd_4000'] = (t-(a0+round((t-a0)/ap)*ap))*MIN
    out[name] = res
# depth against a rigid shift of the all-sector timing, later sectors only
sh = np.arange(-120, 121, 10.); pair = boxes(rows, a0, ap, 4, 2, np.stack([sh/MIN]*2, 1))[1]
out['later_depth_vs_shift_min'] = {str(int(x)): float(u/v) for x, (u, v) in zip(sh, pair)}
# bootstrap of this code's timing from Sectors 1-69 (events resampled, box template, +-60 min and +-60 s in period)
win = collect([r for r in rows if r[0] <= 69], a0, ap, 4, 2)
b = win['bounds']; N = len(b)-1
dts, dps = np.arange(-60, 61, 4.), np.arange(-40, 41, 4.)
num = np.zeros((len(dts), len(dps), N)); den = num.copy()
for i, dt in enumerate(dts):
    for j, dp in enumerate(dps):
        m = (abs(win['x']-dt-dp*win['n']/60.) < 60)/win['sigma']
        for k in range(N):
            q = win['q'][b[k]:b[k+1]]; f = m[b[k]:b[k+1]]; r = f-q@(q.T@f); y = win['y'][b[k]:b[k+1]]/win['sigma'][b[k]]
            num[i, j, k] = -(y@r); den[i, j, k] = r@r
pred = []
nl = round((4000-a0)/ap)
for it in range(2001):
    w = np.ones(N) if it == 0 else np.bincount(rng.integers(N, size=N), minlength=N)
    z = (num@w)/np.sqrt(den@w); i, j = np.unravel_index(z.argmax(), z.shape); pred.append(dts[i]+dps[j]*nl/60.)
out['bootstrap_S1-69_prediction_offset_min_at_btjd_4000'] = dict(best=pred[0], quantiles_2p5_16_50_84_97p5=list(np.percentile(pred[1:], [2.5, 16, 50, 84, 97.5])))
json.dump(out, open(sys.argv[2], 'w'), indent=1, default=float)
