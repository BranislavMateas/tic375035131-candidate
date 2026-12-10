# TRICERATOPS (Giacalone et al. 2021) re-run for TIC 375035131. Adapted from earlier tric.py:
# same folded 2-min PDCSAP light curve construction (0.5-d biweight with transits masked, +-0.3 d window, 10-min bins),
# same SPOC 2-min apertures (sectors 13,39,69,96), tdepth from argv. Options: N, seed, exptime [d], ephemeris.
import warnings; warnings.filterwarnings("ignore")
import glob,sys,json,time,argparse,numpy as np
from astropy.io import fits
from wotan import flatten
ap=argparse.ArgumentParser()
ap.add_argument('--N',type=int,default=1000000); ap.add_argument('--seed',type=int,default=1)
ap.add_argument('--exptime',type=float,default=0.00139); ap.add_argument('--eph',default='new')
ap.add_argument('--depth',type=float,default=1084e-6); ap.add_argument('--out',required=True)
a=ap.parse_args()
import triceratops.triceratops as tr
W='/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437'
tic=375035131
P,t0=(3.962060,2291.52385) if a.eph=='new' else (3.962064,2291.5220)
dur=2.27/24 if a.eph=='new' else 2.2/24
fns=sorted(glob.glob(f'{W}/analysis/data/spoc2min/*{tic:016d}*lc.fits'))
use=[fn for fn in fns if fits.getheader(fn)['SECTOR'] in (13,39,69,96)]
secs=[];aps=[];T=[];F=[]
for fn in fns:
    h=fits.open(fn); x=h[1].data; sec=h[0].header['SECTOR']
    m=(x['QUALITY']==0)&np.isfinite(x['PDCSAP_FLUX'])
    t=x['TIME'][m]; f=x['PDCSAP_FLUX'][m]/np.nanmedian(x['PDCSAP_FLUX'][m])
    ph=((t-t0+P/2)%P)-P/2; intr=np.abs(ph)<0.75*dur
    _,trd=flatten(t[~intr],f[~intr],method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
    r=f/np.interp(t,t[~intr],trd); ok=np.isfinite(r); T.append(ph[ok]); F.append(r[ok])
    if fn in use:
        apm=h[2].data; c0=h[2].header['CRVAL1P']; r0=h[2].header['CRVAL2P']
        yy,xx=np.where((apm&2)>0); secs.append(sec); aps.append(np.c_[xx+c0,yy+r0])
ph=np.concatenate(T); f=np.concatenate(F); m=np.abs(ph)<0.3
ph,f=ph[m],f[m]; be=np.arange(-0.3,0.3001,10/1440); i=np.digitize(ph,be)
kk=[k for k in range(1,len(be)) if (i==k).sum()>10]
bt=np.array([ph[i==k].mean() for k in kk]); bf=np.array([f[i==k].mean() for k in kk])
be_=np.array([f[i==k].std()/np.sqrt((i==k).sum()) for k in kk])
print('ephemeris',a.eph,P,t0,'| apertures from sectors',secs,'| binned pts',len(bt),'| median err ppm',round(np.median(be_)*1e6,1),flush=True)
target=tr.target(ID=tic,sectors=np.array(secs),search_radius=10)
target.calc_depths(tdepth=a.depth,all_ap_pixels=aps)
cols=[c for c in ['ID','Tmag','sep (arcsec)','PA (E of N)','fluxratio','tdepth','mass','rad','Teff','plx','params_estimated'] if c in target.stars.columns]
print(target.stars[cols].head(15).to_string(),flush=True)
np.random.seed(a.seed); t1=time.time()
target.calc_probs(time=bt,flux_0=bf,flux_err_0=float(np.median(be_)),P_orb=P,N=a.N,parallel=True,verbose=0,exptime=a.exptime)
pr=target.probs.copy()
print(f'calc_probs time {time.time()-t1:.0f} s')
print(pr.sort_values('prob',ascending=False).to_string())
print(f'\nFPP = {target.FPP:.5g}   NFPP = {target.NFPP:.5g}')
pr.to_csv(a.out+'_probs.csv',index=False); target.stars[cols].to_csv(a.out+'_stars.csv',index=False)
json.dump(dict(N=a.N,seed=a.seed,exptime=a.exptime,eph=a.eph,P=P,t0=t0,depth=a.depth,FPP=float(target.FPP),NFPP=float(target.NFPP),
  nbin=len(bt),err=float(np.median(be_)),secs=secs),open(a.out+'.json','w'),indent=1)
