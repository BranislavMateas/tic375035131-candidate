# Recompute FPP/NFPP, scenario-family probabilities and the conditional FPP from the earlier TRICERATOPS log
# ($R/logs/tric.txt), which lists only the 10 most probable scenarios plus FPP/NFPP.
import re,sys
R='/home/braniq/.t3/scratch/2026-12-09-som-zivotne-presvedceny-ze-dokazes-22d9213e/results/logs/tric.txt'
L=open(R).read().splitlines(); rows=[]
for l in L:
    m=re.match(r'^\s*\d+\s+(\d+)\s+(\w+)\s+.*\s([0-9.eE+-]+)\s*$',l)
    if m and m.group(2) in ('TP','PTP','DTP','STP','BTP','EB','EBx2P','PEB','PEBx2P','SEB','SEBx2P','DEB','DEBx2P','BEB','BEBx2P','NTP','NEB','NEBx2P'):
        rows.append((int(m.group(1)),m.group(2),float(m.group(3))))
FPP=float(re.search(r'FPP = ([0-9.]+)',open(R).read()).group(1)); NFPP=float(re.search(r'NFPP = ([0-9.]+)',open(R).read()).group(1))
tgt=375035131
for r in rows: print(r)
tp=sum(p for i,s,p in rows if i==tgt and s in('TP','PTP','DTP'))
near=sum(p for i,s,p in rows if i!=tgt); listed=sum(p for *_,p in rows)
fp_t_listed=sum(p for i,s,p in rows if i==tgt and s not in('TP','PTP','DTP'))
unl=1-listed; unl_near=NFPP-near; unl_t=unl-unl_near
print(f'listed total {listed:.6f}; unlisted {unl:.6f} (nearby {unl_near:.5f} from NFPP, target-position {unl_t:.5f})')
print(f'FPP recomputed = 1-(TP+PTP+DTP) = {1-tp:.4f} (log: {FPP}); NFPP listed nearby = {near:.4f} (log: {NFPP})')
fp_t=fp_t_listed+unl_t
print(f'target-position FP (STP+BTP+listed others + unlisted target) = {fp_t:.4f}; conditional FPP (all nearby-star scenarios removed) = {fp_t/(1-NFPP):.4f}')
print(f'  bounds if all unlisted were target FP / none: {(fp_t_listed+unl)/(1-NFPP+unl_near):.4f} / {fp_t_listed/(1-NFPP):.4f}')
