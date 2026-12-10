# TRICERATOPS (Giacalone et al. 2021; package v1.1.0) runs for TIC 375035131: one target initialisation (TIC query + TessCut),
# then several calc_probs runs (configs x random seeds). Light-curve construction identical to the earlier tric.py
# (2-min PDCSAP, 0.5-d biweight with transits masked, phase window +-0.3 d, 10-min bins, err = median bin error).
# Configs ('new2' = new ephemeris with 2-min exptime; 'old10' = old ephemeris with 10-min exptime): 'new'  = refined ephemeris (P=3.962060, T0=2291.52385 BTJD), exptime = 10 min (= bin width)
#          'old'  = earlier tric.py setup (P=3.962064, T0=2291.5220, mask 2.2 h, exptime = package default 2 min)
import warnings; warnings.filterwarnings("ignore")
import glob,sys,json,time,numpy as np,pandas as pd
from astropy.io import fits
from wotan import flatten
import triceratops.triceratops as tr
W='/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437'; OD=W+'/analysis/out/pix/tric/'
tic=375035131; N=int(float(sys.argv[1])); depth=float(sys.argv[2]); plan=[(c,int(s)) for c,s in (x.split(':') for x in sys.argv[3].split(','))]
CFG={'new':dict(P=3.962060,t0=2291.52385,dur=2.27/24,exptime=10/1440),'old':dict(P=3.962064,t0=2291.5220,dur=2.2/24,exptime=0.00139),
     'new2':dict(P=3.962060,t0=2291.52385,dur=2.27/24,exptime=0.00139),'old10':dict(P=3.962064,t0=2291.5220,dur=2.2/24,exptime=10/1440)}
fns=sorted(glob.glob(f'{W}/analysis/data/spoc2min/*{tic:016d}*lc.fits'))
def folded(P,t0,dur):
    T=[];F=[];secs=[];aps=[]
    for fn in fns:
        h=fits.open(fn); x=h[1].data; sec=h[0].header['SECTOR']
        m=(x['QUALITY']==0)&np.isfinite(x['PDCSAP_FLUX'])
        t=x['TIME'][m]; f=x['PDCSAP_FLUX'][m]/np.nanmedian(x['PDCSAP_FLUX'][m])
        ph=((t-t0+P/2)%P)-P/2; intr=np.abs(ph)<0.75*dur
        _,trd=flatten(t[~intr],f[~intr],method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
        r=f/np.interp(t,t[~intr],trd); ok=np.isfinite(r); T.append(ph[ok]); F.append(r[ok])
        if sec in (13,39,69,96):
            apm=h[2].data; c0=h[2].header['CRVAL1P']; r0=h[2].header['CRVAL2P']
            yy,xx=np.where((apm&2)>0); secs.append(sec); aps.append(np.c_[xx+c0,yy+r0])
    ph=np.concatenate(T); f=np.concatenate(F); m=np.abs(ph)<0.3; ph,f=ph[m],f[m]
    be=np.arange(-0.3,0.3001,10/1440); i=np.digitize(ph,be); kk=[k for k in range(1,len(be)) if (i==k).sum()>10]
    bt=np.array([ph[i==k].mean() for k in kk]); bf=np.array([f[i==k].mean() for k in kk]); ee=np.array([f[i==k].std()/np.sqrt((i==k).sum()) for k in kk])
    return bt,bf,float(np.median(ee)),secs,aps
LC={c:folded(CFG[c]['P'],CFG[c]['t0'],CFG[c]['dur']) for c in set(c for c,_ in plan)}
for c in LC: print(c,'binned LC: n=',len(LC[c][0]),'min flux',LC[c][1].min(),flush=True)
secs,aps=LC[plan[0][0]][3],LC[plan[0][0]][4]
target=tr.target(ID=tic,sectors=np.array(secs),search_radius=10)
target.calc_depths(tdepth=depth,all_ap_pixels=aps)
cols=[c for c in ['ID','Tmag','sep (arcsec)','PA (E of N)','fluxratio','tdepth','mass','rad','Teff','logg','plx','params_estimated'] if c in target.stars.columns]
target.stars[cols].to_csv(OD+'stars.csv',index=False); print(target.stars[cols].head(14).to_string(),flush=True)
for c,seed in plan:
    bt,bf,err,_,_=LC[c]; cf=CFG[c]
    np.random.seed(seed); t1=time.time()
    target.calc_probs(time=bt,flux_0=bf,flux_err_0=err,P_orb=cf['P'],N=N,parallel=True,verbose=0,exptime=cf['exptime'])
    pr=target.probs.copy(); tag=f'{c}_N{N:.0e}_s{seed}'.replace('+','')
    pr.to_csv(OD+f'probs_{tag}.csv',index=False)
    tp=pr[pr.ID==tic]; fp_t=tp[~tp.scenario.isin(['TP','PTP','DTP'])].prob.sum()
    print(f'[{tag}] {time.time()-t1:.0f}s nbin={len(bt)} err={err*1e6:.0f}ppm  FPP={target.FPP:.4f} NFPP={target.NFPP:.4f} | '
          + ' '.join(f'{s}={pr[(pr.ID==tic)&(pr.scenario==s)].prob.sum():.4f}' for s in ['TP','PTP','DTP','STP','BTP','EB','EBx2P','PEB','SEB','BEB','BEBx2P'])
          + f' | target-position FP {fp_t:.4f}; conditional FPP (all nearby-star scenarios removed) = {fp_t/tp.prob.sum():.4f}',flush=True)
    json.dump(dict(cfg=c,seed=seed,N=N,depth=depth,FPP=float(target.FPP),NFPP=float(target.NFPP),cond_FPP=float(fp_t/tp.prob.sum()),
                   nbin=len(bt),err=err,**cf),open(OD+f'run_{tag}.json','w'),indent=1)
