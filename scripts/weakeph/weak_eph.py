"""Ephemeris (P, T0) and T14 with uncertainties for the two weaker signals, from the FFI search data.
Transit-masked biweight (0.5 d), symmetric 5-MAD clip, trapezoid least-squares fit; errors scaled by
sqrt(chi2_red) and by the red-noise factor (null std / white) from the search analysis; plus a bootstrap over transit epochs.
Usage: python weak_eph.py LCDIR OUTDIR"""
import warnings; warnings.filterwarnings("ignore")
import sys, json, numpy as np
from wotan import flatten
from scipy.optimize import least_squares
lcdir,out=sys.argv[1],sys.argv[2]
C={199547573:dict(P=2.643437,T0=2393.2467,T14=1.4,red=1.01),382098683:dict(P=4.351693,T0=2251.6987,T14=2.1,red=1.17)}
res={}
for tic,c in C.items():
    z=np.load(f'{lcdir}/{tic}.npz'); t=z['t']; f=z['f'].astype(float); s=z['s']
    P0,T00,dur=c['P'],c['T0'],c['T14']/24
    T=[];F=[];W=[]
    for sec in np.unique(s):
        m=s==sec; tt=t[m]; ff=f[m]/np.nanmedian(f[m]); ph=((tt-T00+P0/2)%P0)-P0/2; intr=np.abs(ph)<1.0*dur
        if (~intr).sum()<50: continue
        _,tr=flatten(tt[~intr],ff[~intr],method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
        r=ff/np.interp(tt,tt[~intr],tr)-1; ok=np.isfinite(r); mad=1.4826*np.nanmedian(np.abs(r[ok&~intr])); ok&=np.abs(r)<5*mad
        T.append(tt[ok]);F.append(r[ok]);W.append(np.full(ok.sum(),1/mad**2))
    t_=np.concatenate(T);f_=np.concatenate(F);w_=np.concatenate(W)
    # reference epoch near the middle of the data (decorrelates P and T0)
    nmid=np.round((np.median(t_)-T00)/P0); Tref0=T00+nmid*P0
    sel=np.abs(((t_-Tref0+P0/2)%P0)-P0/2)<3*dur; t_,f_,w_=t_[sel],f_[sel],w_[sel]
    def model(p,t):
        d,T14,fin,T0,P=p; x=np.abs(((t-T0+P/2)%P)-P/2)*24; Tin=fin*T14; o=np.zeros_like(t)
        full=x<=T14/2-Tin; ing=(x>T14/2-Tin)&(x<T14/2); o[full]=-d; o[ing]=-d*(T14/2-x[ing])/max(Tin,1e-6); return o
    def fit(t,f,w):
        best=None
        for fg in (0.15,0.3,0.45):
            r=least_squares(lambda p:(model(p,t)-f)*np.sqrt(w),[5e-4,c['T14'],fg,Tref0,P0],
               bounds=([0,0.5,0.02,Tref0-0.05,P0-3e-4],[0.01,5,0.5,Tref0+0.05,P0+3e-4]),x_scale=[1e-4,0.1,0.05,1e-3,1e-5])
            if best is None or r.cost<best.cost: best=r
        return best
    b=fit(t_,f_,w_); J=b.jac; red=2*b.cost/(len(f_)-5); cov=np.linalg.pinv(J.T@J)*max(red,1); e=np.sqrt(np.diag(cov))*c['red']
    # bootstrap over epochs
    ep=np.round((t_-Tref0)/P0).astype(int); ue=np.unique(ep); rng=np.random.default_rng(1); bs=[]
    for i in range(200):
        pick=rng.choice(ue,len(ue)); idx=np.concatenate([np.where(ep==k)[0] for k in pick])
        bs.append(fit(t_[idx],f_[idx],w_[idx]).x)
    bs=np.array(bs); ebs=np.std(bs,axis=0)
    names=['depth','T14_h','ingress_frac','T0_BTJD','P_d']
    res[tic]={n:dict(val=float(b.x[i]),err_lsq_red=float(e[i]),err_boot=float(ebs[i]),err_adopt=float(max(e[i],ebs[i]))) for i,n in enumerate(names)}
    res[tic]['T0_BJD']=float(b.x[3]+2457000); res[tic]['n_points']=int(len(t_)); res[tic]['n_epochs']=int(len(ue))
    print(tic, {n:f"{res[tic][n]['val']:.6f} +- {res[tic][n]['err_adopt']:.6f} (lsq {res[tic][n]['err_lsq_red']:.6f}, boot {res[tic][n]['err_boot']:.6f})" for n in names})
json.dump(res,open(f'{out}/weak_eph.json','w'),indent=1)
