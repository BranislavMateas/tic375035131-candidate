"""Depth + consistent masked empirical null for a SUBSET of sectors of one data set (e.g. sectors never used in the
search). Same estimator as weak.py. Usage: python subset.py TIC P T0 T14_h DATASET OUTDIR SECTORS(comma list) LABEL"""
import sys, os, json, numpy as np
secs = set(int(x) for x in sys.argv[7].split(',')); label = sys.argv[8]
sys.argv = sys.argv[:7]
# reuse loader / detrender from weak.py without running its main body
src = open(os.path.join(os.path.dirname(__file__), 'weak.py')).read().split("segs = load()")[0]
exec(src)
segs = [s for s in load() if s[0] in secs]
print(label, 'sectors used:', [s for s, _, _ in segs], flush=True)
from wotan import flatten
def det(off):
    T, F, W = [], [], []
    for sec, t, f in segs:
        msk = np.abs(((t-t0-off*P+P/2) % P)-P/2) < 0.75*T14
        _, tr = flatten(t[~msk], f[~msk], method='biweight', window_length=0.5, break_tolerance=0.4, return_trend=True)
        r = f/np.interp(t, t[~msk], tr)-1; ok = np.isfinite(r)
        mad = 1.4826*np.nanmedian(np.abs(r[ok & ~msk]-np.nanmedian(r[ok & ~msk]))); ok &= np.abs(r) < 5*mad
        T.append(t[ok]); F.append(r[ok]); W.append(np.full(ok.sum(), 1/mad**2))
    return np.concatenate(T), np.concatenate(F), np.concatenate(W)
def dep(t, f, w, off):
    m = np.abs(((t-t0-off*P+P/2) % P)-P/2) < 0.4*T14
    return -np.sum(f[m]*w[m])/np.sum(w[m]), 1/np.sqrt(np.sum(w[m])), int(m.sum()), len(np.unique(np.round((t[m]-t0-off*P)/P)))
t, f, w = det(0.); d, e, n, ntr = dep(t, f, w, 0.)
offs = np.linspace(0.06, 0.94, 300); offs = offs[np.abs(offs-0.5) > 0.05]
nul = np.array([dep(*det(o), o)[0] for o in offs])
r = dict(label=label, dataset=ds, sectors=sorted(secs), depth=d*1e6, err_white=e*1e6, n_in=n, n_transits=ntr, null_n=len(nul),
         null_std=nul.std()*1e6, sigma_emp=d/nul.std(), p_emp=(np.sum(nul >= d)+1)/(len(nul)+1))
print(json.dumps(r)); json.dump(r, open(f'{out}/subset_{tic}_{ds}_{label}.json', 'w'), indent=1)
