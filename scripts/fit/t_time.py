import time, numpy as np, sys
sys.path.insert(0,'.')
from common import *
d=load_2min()
eph=(P_SEARCH,T0_SEARCH,EP_SEARCH,ET0_SEARCH,0.0)
for sec in (1,36,97):
    t,f,e=d[sec]; mask=make_mask(t,eph,[0.0,0.5])
    for meth in ('bw05','pw_bw03','gp'):
        t1=time.time(); r,good,sig,info=detrend_sector(t,f,mask,meth); dt=time.time()-t1
        rr=r[good&~mask]
        print(sec,meth,f'{dt:.1f}s sig={sig*1e6:.0f} kept={good.mean():.4f} freqs={info.get("freqs")} gp={np.round(info.get("gp",[]),2)}',flush=True)
