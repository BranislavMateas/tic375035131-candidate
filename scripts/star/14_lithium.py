"""Lithium left in a single star of the measured luminosity at fixed ages (BHAC15 tracks, initial abundance 1)."""
import numpy as np
from bhac15 import read_tracks

tr = read_tracks()
for L in (0.0211, 0.0233, 0.0255):
    left = []
    for age in np.arange(10, 40.1, 0.5):
        star = []
        for mass in np.unique(tr['M']):
            s = tr['M'] == mass
            x, lt = np.log10(age*1e6), tr['logt'][s]
            if 0.08 <= mass <= 0.6 and lt.min() <= x <= lt.max():
                star.append((np.interp(x, lt, tr['logL'][s]), np.interp(x, lt, tr['logLi'][s])))
        star = np.array(sorted(star))
        left.append((age, 10**np.interp(np.log10(L), star[:, 0], star[:, 1])))
    left = np.array(left)
    shown = ', '.join(f'{a:.0f} Myr {100*v:.3g}%' for a, v in left if a in (10, 15, 18, 20, 22, 24, 26, 30))
    print(f'L={L:.4f}: {shown}; 90% lost at {np.interp(-0.1, -left[:, 1], left[:, 0]):.1f} Myr')
