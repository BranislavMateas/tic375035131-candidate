# Aggregate the TRICERATOPS runs (run_*.json, probs_*.csv) into per-config mean/std/range and scenario-family sums.
import glob,json,numpy as np,pandas as pd
OD='/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/out/pix/tric/'
rows=[]
for f in sorted(glob.glob(OD+'run_*N1e06*.json')):
    j=json.load(open(f)); p=pd.read_csv(f.replace('run_','probs_').replace('.json','.csv'))
    t=p[p.ID==375035131]; n=p[p.ID!=375035131]
    fam=lambda ss: t[t.scenario.isin(ss)].prob.sum()
    rows.append(dict(cfg=j['cfg'],seed=j['seed'],FPP=j['FPP'],NFPP=j['NFPP'],cond_FPP=j['cond_FPP'],
        planet_on_target=fam(['TP','PTP','DTP']),STP=fam(['STP']),BTP=fam(['BTP']),EB_target=fam(['EB','EBx2P','PEB','PEBx2P','SEB','SEBx2P','DEB','DEBx2P']),
        BEB=fam(['BEB','BEBx2P']),NTP=n[n.scenario=='NTP'].prob.sum(),NEB=n[n.scenario.isin(['NEB','NEBx2P'])].prob.sum(),
        N134=n[n.ID==375035134].prob.sum(),N130=n[n.ID==375035130].prob.sum(),N137=n[n.ID==375035137].prob.sum(),Nother=n[~n.ID.isin([375035134,375035130,375035137])].prob.sum()))
T=pd.DataFrame(rows); pd.set_option('display.width',250)
print(T.round(4).to_string())
g=T.groupby('cfg').agg(['mean','std','min','max','count'])
print(g[['FPP','NFPP','cond_FPP','STP']].round(4).to_string())
print('ALL runs: FPP %.3f-%.3f, NFPP %.3f-%.3f, cond_FPP %.3f-%.3f'%(T.FPP.min(),T.FPP.max(),T.NFPP.min(),T.NFPP.max(),T.cond_FPP.min(),T.cond_FPP.max()))
T.to_csv(OD+'runs_summary.csv',index=False)
