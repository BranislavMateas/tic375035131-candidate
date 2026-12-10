"""Apply the automated vetting (vet.py, thresholds of candidates.py) to the blind TOI-700 detections."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(__file__)); import vet
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
r = json.load(open(f'{A}/out/search/toi700.json'))
out = []
nstrong = sum(p['sde'] >= 12 for p in r['blind']['peaks'])
for p in r['blind']['peaks']:
    v = vet.vet(f'{A}/data/lc_ffi/TOI700_150428135.npz', p['P'], p['t0'], max(p['dur_h'], 0.6), r['R'], r['M'])
    ok = dict(oe=v['oe_sig'] < 3, sec=v['sec_sig'] < 3, cen=v['cen_sig'] < 4, maxfrac=v['maxfrac'] < 0.4, snr=v['snr'] > 8, dur=v['dur_ratio'] < 1.8, nstrong=nstrong <= 2)
    v.update(it=p['it'], tests=ok, pass_all=all(ok.values()), nstrong=nstrong); out.append(v)
    print(p['it'], 'P=%.5f' % p['P'], {k: round(v[k], 2) for k in ('depth_ppm', 'snr', 'oe_sig', 'sec_sig', 'cen_sig', 'maxfrac', 'dur_ratio')}, ok, 'PASS' if all(ok.values()) else 'FAIL')
json.dump(out, open(f'{A}/out/search/toi700_vet.json', 'w'), indent=1, default=float)
