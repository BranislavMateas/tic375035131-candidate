"""Validation of the blind search on TOI-700 (TIC 150428135).
1) blind: search.run() exactly as used for the 1,673-star search (3 BLS iterations max, stop if SDE<9).
2) diagnostic (NOT blind, clearly labelled): same BLS/SDE machinery, 6 iterations, no stopping, and the
   SDE/SNR of the BLS spectrum at the literature periods at every iteration.
Usage: python toi700.py <npz> <R> <M> <out.json>
"""
import warnings; warnings.filterwarnings("ignore")
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(__file__)); import search
from scipy.ndimage import median_filter

fn, R, M, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
# literature periods (Gilbert et al. 2023, ApJL 944, L35, Table; b,c,d also Gilbert+2020/Rodriguez+2020)
LIT = dict(b=9.977219, c=16.051137, d=37.42396, e=27.80978)

blind = search.run(fn, R, M)
print('BLIND run():', json.dumps(blind['peaks'], indent=0))

# diagnostic
t, f, s, win = search.prep(fn, R, M)
tb, fb, w, sb = search.tobins(t, f, s, 30)
T = tb[-1]-tb[0]; tref = tb[0]; tt = tb-tref
P = search.period_grid(R, M, T)
tc = search.tdur(P, R, M); bw = np.maximum(tc/3, 10/1440)
keep = np.ones(len(tt), bool); diag = []
for it in range(6):
    snr, bt0, bdur, bdep = search.bls(tt[keep], fb[keep], w[keep], P, np.array([0.4, 0.7, 1.0, 1.35]), tc, bw)
    k = min(2001, len(snr)//10*2+1)
    med = median_filter(snr, k, mode='nearest'); dev = snr-med
    mad = median_filter(np.abs(dev), k, mode='nearest')*1.4826
    mad = np.maximum(mad, 0.5*1.4826*np.median(np.abs(dev)))
    sde = dev/mad
    valid = (P > 0.52) & (P < 38.5)
    i = int(np.argmax(np.where(valid, sde, -1e9))); p = P[i]
    atlit = {}
    for name, pl in LIT.items():
        j = np.where(np.abs(P/pl-1) < 0.0005)[0]   # +-0.05% window around literature period
        jj = j[np.argmax(sde[j])]
        atlit[name] = dict(P=float(P[jj]), sde=float(sde[jj]), snr=float(snr[jj]), depth_ppm=float(bdep[jj]*1e6),
                           dur_h=float(bdur[jj]*24), t0=float(bt0[jj]+tref))
    # rank of the highest-SDE independent peak
    diag.append(dict(it=it, P=float(p), t0=float(bt0[i]+tref), sde=float(sde[i]), snr=float(snr[i]),
                     depth_ppm=float(bdep[i]*1e6), dur_h=float(bdur[i]*24), at_literature=atlit))
    print('diag it', it, 'P=%.5f SDE=%.2f SNR=%.2f depth=%.0f' % (p, sde[i], snr[i], bdep[i]*1e6),
          {n: (round(a['sde'], 1), round(a['snr'], 1)) for n, a in atlit.items()}, flush=True)
    allin = np.abs(((tt-bt0[i]+p/2) % p)-p/2) < bdur[i]
    keep &= ~allin
json.dump(dict(R=R, M=M, lit=LIT, blind=blind, diagnostic=diag, nper=len(P), T=float(T)), open(out, 'w'), indent=1)
