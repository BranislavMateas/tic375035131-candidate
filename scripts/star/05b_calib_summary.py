"""Summarise the BANYAN calibration: how many comparison stars are at least as 'young-looking' as the target."""
import sys, numpy as np, pandas as pd
OUT = sys.argv[1]; s = pd.read_csv(f'{OUT}/banyan_calib_25deg.csv')
pm, p18 = 2.315e-4, 0.4254   # target values (04_banyan.log)
mm = (s.bp_rp > 1.5) & (s.bp_rp < 3.5)
for lab, k in [('all 2000', np.ones(len(s), bool)), ('M/late-K (1.5<BP-RP<3.5) on/below EEM MS', (mm & (s.dMG < 0)).values),
               ('M/late-K >0.75 mag above EEM MS', (mm & (s.dMG > 0.75)).values)]:
    t = s[k]
    a = (t.pfield_MOCAdb2026 <= pm); b = (t.pfield_Gagne2018 <= p18)
    print(f'{lab}: N={len(t)}; P_field(MOCAdb) <= target: {a.sum()} ({a.mean()*100:.2f}%); P_field(2018) <= target: {b.sum()} ({b.mean()*100:.2f}%); both: {(a & b).sum()} ({(a & b).mean()*100:.2f}%)')
