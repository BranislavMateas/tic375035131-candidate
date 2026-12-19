"""Figure of the independent analysis, from data/independent/wide.json.

Usage: python scripts/independent/fig.py [output.pdf]
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/independent'))
from occult import STEP, profile  # noqa: E402

r = json.loads((ROOT / 'data/independent/wide.json').read_text())
out = sys.argv[1] if len(sys.argv) > 1 else ROOT / 'paper/figures/fig_independent.pdf'
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                     'legend.fontsize': 7, 'font.family': 'serif', 'mathtext.fontset': 'dejavuserif',
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'pdf.fonttype': 42})
DATA, MODEL, GREY = '#1f3b73', '#c0392b', '0.55'

fig, (a, b) = plt.subplots(2, 1, figsize=(3.4, 4.3), gridspec_kw={'hspace': 0.36}, constrained_layout=False)
f, best = r['figure'], r['fit']
a.axhline(0, color=GREY, lw=0.6)
a.errorbar(f['time_h'], f['flux_ppm'], f['conditional_error_ppm'], fmt='o', ms=2.8, color=DATA, lw=0.8, label='data, 15-min bins')
x = np.linspace(-3.5, 3.5, 1201)
vals = profile(*(best[k] for k in ('k', 'b', 'u1', 'u2', 't14_min', 'period_d')), 1.)
a.plot(x, -np.interp(60 * abs(x) / STEP, np.arange(len(vals)), vals, right=0.), color=MODEL, lw=1.2, label='independent model')
a.set(xlim=(-3.5, 3.5), ylim=(-2350, 1500), yticks=[-2000, -1000, 0, 1000],
      xlabel='Time from mid-transit [h]', ylabel='Relative flux [ppm]')
a.legend(loc='lower center', frameon=False, ncol=2, columnspacing=1.5)
a.text(0.02, 0.97, '(a)', transform=a.transAxes, va='top', fontweight='bold')

boxes = {int(k): v for k, v in r['rotation']['boxes'].items() if k != 'half'}
n = np.array(sorted(boxes))
d, e = (np.array([boxes[i][k] for i in n]) for k in ('depth_ppm', 'err_ppm'))
b.axhline(0, color=GREY, lw=0.6)
m = n != 0
b.errorbar(n[m], d[m], e[m], fmt='s', ms=3, color=GREY, lw=0.8, label='same rotation phase, no transit')
b.errorbar(n[~m], d[~m], e[~m], fmt='o', ms=4, color=DATA, lw=1.0, label='predicted transits')
b.set(xlim=(-10.8, 10.8), ylim=(-600, 2000), yticks=[-500, 0, 500, 1000, 1500, 2000], xticks=range(-10, 11, 5),
      xlabel='Shift [stellar rotations]', ylabel='Box depth [ppm]')
b.legend(loc='upper right', frameon=False)
b.text(0.02, 0.97, '(b)', transform=b.transAxes, va='top', fontweight='bold')
fig.savefig(out, bbox_inches='tight', metadata={'CreationDate': None})
