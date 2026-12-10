"""Prior-knowledge check against SPOC TCEs for the three candidates (and their TIC neighbours within 150").
2-min: data/tce2min.csv.gz = all MAST SPOC TCE statistics files s0001-s0109 incl. multi-sector runs (file list identical
to https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html on 2026-12-10).
FFI: TESS-SPOC DV target list (S36-S86 + S56-S69 multi-sector; all DV download scripts on MAST on 2026-12-10).
Alias test: P_tce/P within 1% of k or 1/k (k=1..5) or 3/2, 2/3; and phase of the TCE epoch on the candidate ephemeris."""
import numpy as np, pandas as pd
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
O = '/tmp/claude-1000/-home-braniq--t3-scratch-2026-12-09-som-zivotne-presvedceny-ze-dokazes-22d9213e/186e6a24-5754-40e6-b6e5-29aaf8b396bf/scratchpad'
C = {375035131: (3.962060, 2291.52385), 199547573: (2.643437, 2393.2467), 382098683: (4.351693, 2251.6987)}
tce = pd.read_csv(f'{A}/data/tce2min.csv.gz'); ffi = set(int(x) for x in open(f'{O}/tce/spoc_ffi_tce_tics.txt'))
R = [1, 2, 3, 4, 5, 1/2, 1/3, 1/4, 1/5, 3/2, 2/3]
for tic, (P, t0) in C.items():
    nb = pd.read_csv(f'{A}/out/search/tic_nb_{tic}.csv')
    ids = nb.ID.astype(int).tolist()
    m = tce[tce.ticid.isin(ids)].copy()
    m['ratio'] = m.tce_period/P
    m['alias'] = m.ratio.apply(lambda r: any(abs(r/k-1) < 0.01 for k in R))
    m['ep_phase'] = (((m.tce_time0bt-t0)/P+0.5) % 1)-0.5
    print(f'== TIC {tic} P={P}: 2-min TCEs on target: {int((m.ticid==tic).sum())}, on TIC neighbours <150": {int((m.ticid!=tic).sum())};'
          f' alias matches: {int(m.alias.sum())}; TIC in TESS-SPOC FFI DV list: {tic in ffi}; neighbours in FFI DV list: {[i for i in ids if i in ffi and i!=tic]}')
    if len(m): print(m.sort_values('tce_period')[['ticid', 'sectors', 'tce_period', 'ratio', 'alias', 'tce_time0bt', 'ep_phase', 'tce_depth', 'tce_duration']].round(4).to_string())
