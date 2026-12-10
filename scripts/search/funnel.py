"""Vetting funnel for the blind search, reconstructed from res_mk.jsonl (search output) and cands.csv (vetted table).
Re-implements the pre-selection of candidates.py (without re-running vet) and checks it reproduces cands.csv.
"""
import json, sys, os, numpy as np, pandas as pd
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
OUT = f'{A}/out/search'
r = [json.loads(l) for l in open(f'{A}/data/aux/res_mk.jsonl')]
print('stars in res_mk.jsonl', len(r), 'with peaks', sum('peaks' in x for x in r), 'errors', sum('err' in x for x in r))
L = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s); L.append(s)

# --- per-star search stats
nper = np.array([x['nper'] for x in r]); T = np.array([x['T'] for x in r]); win = np.array([x['win'] for x in r])
p('period-grid size: min %d median %d max %d' % (nper.min(), np.median(nper), nper.max()))
p('baseline T [d]: min %.0f median %.0f max %.0f' % (T.min(), np.median(T), T.max()))
p('biweight window [d]: values', dict(zip(*np.unique(np.round(win, 3), return_counts=True))))
p('noise per 30-min bin [ppm]: median %.0f, 10-90%%: %.0f-%.0f' % tuple(np.percentile([x['noise20_ppm'] for x in r], [50, 10, 90])))
p('runtime per star [s]: median %.0f' % np.median([x['sec'] for x in r]))

rows = []
for x in r:
    strong = sum(q['sde'] >= 12 for q in x['peaks'])
    for q in x['peaks']:
        rows.append(dict(tic=x['tic'], R=x['R'], M=x['M'], Tmag=x['Tmag'], Teff=x['Teff'], noise=x['noise20_ppm'], nstrong=strong, **q))
c = pd.DataFrame(rows); c['repeat'] = c.get('repeat', False).fillna(False).astype(bool)
c['rp'] = np.sqrt(c.depth_ppm.clip(lower=0)/1e6)*c.R*109.1
npk = c.groupby('tic').size()
p('BLS iterations per star:', npk.value_counts().sort_index().to_dict(), ' total peaks', len(c))
p('stars whose first peak has SDE>=9 (search continued):', int((c[c.it == 0].sde >= 9).sum()))
p('peaks with SDE>=9:', int((c.sde >= 9).sum()), ' SDE>=10:', int((c.sde >= 10).sum()))
# crowding (as candidates.py)
s = c[c.sde >= 10]; lp = np.log10(s.P)
h, e = np.histogram(lp, bins=np.arange(-0.35, 1.65, 0.004))
crowd = e[:-1][h >= max(4, np.percentile(h, 99.5))]
c['crowdP'] = c.P.apply(lambda P: any(abs(np.log10(P)-x-0.002) < 0.004 for x in crowd))
alias = lambda P: any(abs(P-k) < 0.01*k for k in (0.5, 1)) or abs(P-13.7) < 0.4 or abs(P-27.4) < 0.8
c['alias'] = c.P.apply(alias)
p('crowded period bins (centre P, d):', np.round(10**(crowd+0.002), 3).tolist())
# sequential funnel
m = c.sde >= 10; p('[1] peaks SDE>=10:', int(m.sum()), 'on', c[m].tic.nunique(), 'stars')
for lab, cut in [('BLS SNR>=9', c.snr >= 9), ('>=3 transits', c.ntr >= 3), ('not a repeat/harmonic of an earlier peak', ~c.repeat),
                 ('not in crowded period bin', ~c.crowdP), ('not near 0.5/1 d or 13.7/27.4 d', ~c.alias), ('Rp<30 Re', c.rp < 30)]:
    before = int(m.sum()); m = m & cut; p(f'    after {lab}: {int(m.sum())} (removed {before-int(m.sum())})')
cand = c[m].copy()
v = pd.read_csv(f'{A}/data/cands.csv')
key = lambda d: set(zip(d.tic, np.round(d.P, 6)))
p('pre-selection reproduces cands.csv:', key(cand) == key(v), len(cand), len(v))
# vetting tests (values from cands.csv, computed by vet.py in the earlier run)
tests = [('odd/even |diff| < 3 sigma', v.v_oe_sig.fillna(0) < 3), ('secondary < 3 sigma', v.v_sec_sig.fillna(0) < 3),
         ('centroid < 4 sigma', v.v_cen_sig.fillna(0) < 4), ('max single-transit SNR^2 fraction < 0.4', v.v_maxfrac < 0.4),
         ('fold SNR > 8', v.v_snr > 8), ('T14 / T14(central,circ) < 1.8', v.v_dur_ratio < 1.8),
         ('<=2 peaks with SDE>=12 on the star', v.nstrong <= 2)]
p('[2] vetting of', len(v), 'signals (independent failures):')
for lab, ok in tests: p(f'    fail {lab}: {int((~ok).sum())}')
allok = np.logical_and.reduce([ok for _, ok in tests])
p('    pass all:', int(allok.sum()), ' (cands.csv pass column:', int(v['pass'].sum()), ')')
seq = np.ones(len(v), bool)
for lab, ok in tests:
    b = seq.sum(); seq &= ok.values; p(f'    sequential after {lab}: {seq.sum()} (removed {b-seq.sum()})')
v.to_csv(f'{OUT}/funnel_cands_with_flags.csv', index=False)
c.to_csv(f'{OUT}/all_bls_peaks.csv', index=False)
open(f'{OUT}/funnel.txt', 'w').write('\n'.join(L)+'\n')
