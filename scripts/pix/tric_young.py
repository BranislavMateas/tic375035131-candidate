# TRICERATOPS sensitivity run requested by the interim (Gemini) review: same scene/apertures as tric_multi.py, but
# (1) target stellar parameters replaced by young-star values (TIC values are main-sequence relations),
# (2) folded light curve from the primary pw_bw03 detrending, errors inflated by the red-noise factor beta.
# Usage: python tric_young.py N depth beta [CONTRAST]
# CONTRAST (separation in arcsec, magnitudes) is applied in the TESS band. The archived gaia_dr4_contrast.csv is a
# monotonic envelope of the 50% recovery curve for G = 13.5-15.5 in Harrison et al. (2026, Fig. 2), capped at 4 mag. It
# describes an average Gaia DR4 source and is not a measurement of this star.
import warnings; warnings.filterwarnings("ignore")
import sys,os,json,time,numpy as np
import lightkurve as lk
import triceratops.triceratops as tr
from astropy.io import fits
import glob
# Reuse locally cached 22x22 TessCut cutouts from the earlier tric_multi run to avoid MAST TessCut timeouts.
_cache_dir = os.path.expanduser('~/.lightkurve/cache/tesscut')
class _CachedSearch:
    def __init__(self, sec): self.sec = int(sec)
    def download_all(self, cutout_size=None, **kw):
        from cutouts import find_target_cutout
        return [lk.read(str(find_target_cutout(_cache_dir, self.sec)))]
lk.search_tesscut = lambda target=None, sector=None, **kw: _CachedSearch(sector)
from pix_paths import RAW, FIT, OD
tic=375035131; N=int(float(sys.argv[1])); depth=float(sys.argv[2]); beta=float(sys.argv[3])
contrast=sys.argv[4] if len(sys.argv)>4 else None; prefix='gaia' if contrast else 'young'
P,t0=3.962060,2291.52385
z=np.load(FIT / 'lc_2min_pw_bw03_ffionly.npz'); t=z['t']; f=z['f']+1.0
ph=((t-t0+P/2)%P)-P/2; m=np.abs(ph)<0.3; ph,f=ph[m],f[m]
be=np.arange(-0.3,0.3001,10/1440); i=np.digitize(ph,be); kk=[k for k in range(1,len(be)) if (i==k).sum()>10]
bt=np.array([ph[i==k].mean() for k in kk]); bf=np.array([f[i==k].mean() for k in kk]); ee=np.array([f[i==k].std()/np.sqrt((i==k).sum()) for k in kk])
err=float(np.median(ee))*beta
secs=[];aps=[]
for fn in sorted(glob.glob(f'{RAW}/spoc2min/*{tic:016d}*lc.fits')):
    h=fits.open(fn); sec=h[0].header['SECTOR']
    if sec in (13,39,69,96):
        apm=h[2].data; c0=h[2].header['CRVAL1P']; r0=h[2].header['CRVAL2P']; yy,xx=np.where((apm&2)>0); secs.append(sec); aps.append(np.c_[xx+c0,yy+r0])
target=tr.target(ID=tic,sectors=np.array(secs),search_radius=10)
target.calc_depths(tdepth=depth,all_ap_pixels=aps)
STAR={'young34':dict(mass=0.275,rad=0.49,Teff=3220.),'young_free':dict(mass=0.18,rad=0.49,Teff=3220.),'tic':None}
orig=target.stars.loc[0,['mass','rad','Teff','logg']].to_dict()
for name,par in STAR.items():
    for k,v in orig.items(): target.stars.loc[0,k]=v
    if par:
        for k,v in par.items(): target.stars.loc[0,k]=v
        target.stars.loc[0,'logg']=np.log10(6.674e-8*par['mass']*1.989e33/(par['rad']*6.957e10)**2)
    for seed in (1,2,3,4,5):
        np.random.seed(seed); t1=time.time()
        target.calc_probs(time=bt,flux_0=bf,flux_err_0=err,P_orb=P,N=N,parallel=True,verbose=0,exptime=10/1440,contrast_curve_file=contrast)
        pr=target.probs.copy(); tp=pr[pr.ID==tic]; fp_t=tp[~tp.scenario.isin(['TP','PTP','DTP'])].prob.sum()
        tag=f'{prefix}_{name}_s{seed}'; pr.to_csv(OD+f'probs_{tag}.csv',index=False)
        r=dict(star=name,seed=seed,N=N,depth=depth,beta=beta,err=err,nbin=len(bt),FPP=float(target.FPP),NFPP=float(target.NFPP),cond_FPP=float(fp_t/tp.prob.sum()),
               STP=float(tp[tp.scenario=='STP'].prob.sum()),star_params={k:float(target.stars.loc[0,k]) for k in ('mass','rad','Teff','logg')})
        json.dump(r,open(OD+f'run_{tag}.json','w'),indent=1)
        print(f'[{tag}] {time.time()-t1:.0f}s err={err*1e6:.0f}ppm FPP={r["FPP"]:.4f} NFPP={r["NFPP"]:.4f} condFPP={r["cond_FPP"]:.4f} STP={r["STP"]:.4f} star={r["star_params"]}',flush=True)
