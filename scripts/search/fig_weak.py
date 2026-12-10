"""Paper figure: phase-folded light curves of the two lower-confidence signals in each data set.
Detrending as in weak.py (variant M: biweight 0.5 d with the transit window masked). Points = weighted means in
20-min phase bins; error bars = white error x the empirical red-noise factor of that data set (weak_*.json, variant M).
Dashed line = in-transit mean depth (|phase| < 0.4 T14) from weak_*.json / subset json. Shaded = +-T14/2."""
import warnings; warnings.filterwarnings("ignore")
import sys, os, json, numpy as np
from wotan import flatten
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
OUT = f'{A}/out/search/weak'; FIG = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/paper/figures'
os.makedirs(FIG, exist_ok=True)
src = open(os.path.join(os.path.dirname(__file__), 'weak.py')).read().split("segs = load()")[0]

def prepared(tic, P, t0, T14h, ds, secs=None):
    g = dict(__name__='w'); sys.argv = ['x', str(tic), str(P), str(t0), str(T14h), ds, OUT]; exec(src, g)
    segs = g['load'](); segs = [s for s in segs if secs is None or s[0] in secs]
    T14 = T14h/24; T, F, W = [], [], []
    for sec, t, f in segs:
        msk = np.abs(((t-t0+P/2) % P)-P/2) < 0.75*T14
        _, tr = flatten(t[~msk], f[~msk], method='biweight', window_length=0.5, break_tolerance=0.4, return_trend=True)
        r = f/np.interp(t, t[~msk], tr)-1; ok = np.isfinite(r)
        mad = 1.4826*np.nanmedian(np.abs(r[ok & ~msk]-np.nanmedian(r[ok & ~msk]))); ok &= np.abs(r) < 5*mad
        T.append(t[ok]); F.append(r[ok]); W.append(np.full(ok.sum(), 1/mad**2))
    return np.concatenate(T), np.concatenate(F), np.concatenate(W)

S87 = {87, 88, 89, 90, 93, 94, 95, 96, 97, 98}
panels = [
 (199547573, 2.643437, 2393.2467, 1.4, 'ffi', None, 'TESS-SPOC FFI (S14–85, search data)', f'{OUT}/weak_199547573_ffi.json'),
 (199547573, 2.643437, 2393.2467, 1.4, 'spoc2min', None, 'SPOC 2-min (24 sectors)', f'{OUT}/weak_199547573_spoc2min.json'),
 (199547573, 2.643437, 2393.2467, 1.4, 'qlp', None, 'QLP (S14–85)', f'{OUT}/weak_199547573_qlp.json'),
 (382098683, 4.351693, 2251.6987, 2.1, 'ffi', None, 'TESS-SPOC FFI (S1–69, search data)', f'{OUT}/weak_382098683_ffi.json'),
 (382098683, 4.351693, 2251.6987, 2.1, 'qlp', set(range(1, 87)), 'QLP (S1–69)', None),
 (382098683, 4.351693, 2251.6987, 2.1, 'qlp', S87, 'QLP (S87–98, not used in search)', f'{A}/out/search/split/subset_382098683_qlp_S87-98_fullFFIephem.json'),
]
fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.4), sharex='row', sharey='row')
col = '#2a5caa'
for ax, (tic, P, t0, T14h, ds, secs, lab, js) in zip(axs.flat, panels):
    t, f, w = prepared(tic, P, t0, T14h, ds, secs)
    jall = json.load(open(f'{OUT}/weak_{tic}_{ds}.json'))
    scale = jall['red_noise_scale_M']
    ph = (((t-t0+P/2) % P)-P/2)*24; m = np.abs(ph) < 3*T14h
    inn = np.abs(ph) < 0.4*T14h
    dep = -np.sum(f[inn]*w[inn])/np.sum(w[inn])*1e6
    bins = np.arange(-3*T14h, 3*T14h+1e-9, 1/3)
    idx = np.digitize(ph[m], bins); bx, by, be = [], [], []
    for k in range(1, len(bins)):
        q = idx == k
        if q.sum() < 5: continue
        bx.append(ph[m][q].mean()); by.append(np.average(f[m][q], weights=w[m][q])*1e6); be.append(scale/np.sqrt(w[m][q].sum())*1e6)
    ax.axvspan(-T14h/2, T14h/2, color='0.92', lw=0)
    ax.axhline(0, color='0.5', lw=0.6)
    ax.axhline(-dep, color='0.25', lw=0.8, ls='--')
    ax.errorbar(bx, by, be, fmt='o', ms=2.5, color=col, ecolor=col, elinewidth=0.7, capsize=0)
    ax.set_title(f'TIC {tic}\n{lab}', fontsize=7.5)
    ax.text(0.03, 0.04, f'{dep:.0f} ppm', transform=ax.transAxes, fontsize=7)
    ax.tick_params(labelsize=7)
for ax in axs[:, 0]: ax.set_ylabel('relative flux [ppm]', fontsize=8)
for ax in axs[1]: ax.set_xlabel('hours from predicted mid-transit', fontsize=8)
for ax in axs[0]: ax.set_xlabel('hours from predicted mid-transit', fontsize=8)
axs[0, 0].set_ylim(-1600, 900); axs[1, 0].set_ylim(-900, 500)
plt.tight_layout()
plt.savefig(f'{FIG}/weak_candidates_fold.pdf'); plt.savefig(f'{OUT}/weak_candidates_fold.png', dpi=200)
print('saved')
