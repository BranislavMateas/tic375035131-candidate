"""Cross-match the 21 signals that passed the automated vetting against SPOC 2-min TCEs (tce2min.csv.gz, all
MAST TCE stat files s0001-s0109 incl. multi-sector runs), the TESS-SPOC FFI DV target list (S36-S86), and the
ExoFOP TOI/CTOI tables downloaded 2026-12-10. Period match: P/P_tce or P_tce/P within 0.2% of an integer 1..5
(strict) and, separately, the original candidates.py rule (any integer, 1% tolerance)."""
import numpy as np, pandas as pd
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
O = '/tmp/claude-1000/-home-braniq--t3-scratch-2026-12-09-som-zivotne-presvedceny-ze-dokazes-22d9213e/186e6a24-5754-40e6-b6e5-29aaf8b396bf/scratchpad'
v = pd.read_csv(f'{A}/out/search/funnel_cands_with_flags.csv'); v = v[v['pass']]
tce = pd.read_csv(f'{A}/data/tce2min.csv.gz')
ffi = set(int(x) for x in open(f'{O}/tce/spoc_ffi_tce_tics.txt'))
toi = pd.read_csv(f'{A}/out/search/catalogs/exofop_toi_2026-12-10.csv')
ctoi = pd.read_csv(f'{A}/out/search/catalogs/exofop_ctoi_2026-12-10.csv')
def ratio_match(P, Q, tol, kmax):
    r = P/Q
    for x in (r, 1/r):
        k = round(x)
        if 1 <= k <= kmax and abs(x-k) < tol*k: return k if x is r else 1/k
    return None
rows = []
for _, s in v.iterrows():
    m = tce[tce.ticid == s.tic]
    strict = [(t.tce_period, t.sectors, t.tce_depth, ratio_match(s.P, t.tce_period, 0.002, 5)) for t in m.itertuples()]
    strict = [x for x in strict if x[3] is not None]
    loose = [t.tce_period for t in m.itertuples() if ratio_match(s.P, t.tce_period, 0.01, 10**6) is not None]
    tt = toi[toi['TIC ID'] == s.tic]; cc = ctoi[ctoi['TIC ID'] == s.tic]
    rows.append(dict(tic=s.tic, P=round(s.P, 5), depth=round(s.depth_ppm), snr=round(s.snr, 1), sde=round(s.sde, 1), rp=round(s.rp, 2),
                     n2minTCE=len(m), strict_match=';'.join(f'{p:.4f}({sec},{d:.0f}ppm,k={k if k>=1 else "1/%d"%round(1/k)})' for p, sec, d, k in strict[:3]),
                     n_strict=len(strict), loose_match=';'.join(f'{p:.4f}' for p in loose[:2]), ffiTCE_tic=s.tic in ffi,
                     TOI=';'.join(f"{t.TOI}:P={t['Period (days)']}" for _, t in tt.iterrows()),
                     CTOI=';'.join(f"{t.CTOI}:P={t['Period (days)']}" for _, t in cc.iterrows())))
d = pd.DataFrame(rows)
pd.set_option('display.width', 300); pd.set_option('display.max_colwidth', 90)
print(d.to_string())
d.to_csv(f'{A}/out/search/pass21_crossmatch.csv', index=False)
