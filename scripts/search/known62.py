"""Strict TCE / TOI / CTOI cross-match for all 62 pre-selected signals (same rule as known21.py)."""
import numpy as np, pandas as pd, glob
from survey_paths import RAW, SEARCH
v=pd.read_csv(f'{SEARCH}/funnel_cands_with_flags.csv'); tce=pd.read_csv(f'{RAW}/tce2min.csv.gz')
ffi=set(int(x) for x in open(f'{RAW}/tce/spoc_ffi_tce_tics.txt'))
toi=pd.read_csv(f'{SEARCH}/catalogs/exofop_toi_2026-12-10.csv'); ctoi=pd.read_csv(f'{SEARCH}/catalogs/exofop_ctoi_2026-12-10.csv')
def rm(P,Q,tol=0.002,kmax=5):
    r=P/Q
    return any(1<=round(x)<=kmax and abs(x-round(x))<tol*round(x) for x in (r,1/r))
v['tce_strict']=[any(rm(s.P,q) for q in tce[tce.ticid==s.tic].tce_period) for s in v.itertuples()]
v['has_2min_tce']=v.tic.isin(set(tce.ticid)); v['ffi_dv_tic']=v.tic.isin(ffi)
v['toi_now']=v.tic.isin(set(toi['TIC ID'])); v['ctoi_now']=v.tic.isin(set(ctoi['TIC ID']))
print('62 signals on', v.tic.nunique(), 'stars')
print('strict 2-min TCE period match:', v.tce_strict.sum(), '| pass & strict:', (v['pass']&v.tce_strict).sum(), '| fail & strict:', (~v['pass']&v.tce_strict).sum())
print('star has any 2-min TCE:', v.has_2min_tce.sum(), '| TIC in TESS-SPOC FFI DV (S36-86):', v.ffi_dv_tic.sum())
print('TIC in TOI table 2026-12-10:', v.toi_now.sum(), ' CTOI:', v.ctoi_now.sum())
print(v[v.toi_now|v.ctoi_now][['tic','P','pass']])
v.to_csv(f'{SEARCH}/funnel_cands_with_flags.csv',index=False)
