# Sky-frame in-transit centroid test for TIC 375035131 with per-sector PRF-based predictions for each source hypothesis.
# Inputs: SPOC 2-min LC files (MOM_CENTR1/2, PDCSAP/SAP, aperture HDU 2 + WCS), Gaia DR3 (gaia_dr3_180as.csv),
#         official TESS PRF models (archive.stsci.edu/missions/tess/models/prf_fitsfiles) read with the TESS_PRF package.
# Output: out/pix/centroid_*.{csv,npz,txt}
import warnings; warnings.filterwarnings("ignore")
import argparse
from pathlib import Path
import glob,sys,json,numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from wotan import flatten
from scipy import stats
from PRF import TESS_PRF

from pix_paths import RAW, OUT
PRFDIR=OUT+'prf/'
tic=375035131; P=3.962060; t0=2291.52385; T14=2.27/24
TMAG_TARGET_TIC=13.4581          # TIC v8 Tmag of the target (Gaia-colour relation is at its red limit)
NAMED={5477414712199334016:'target',5477414677839595776:'TIC 375035134',5477414673543374976:'TIC 375035130',5477414677839595136:'TIC 375035137'}

parser = argparse.ArgumentParser(description="Test candidate hosts using TESS centroid shifts.")
parser.add_argument("--signal", choices=("primary", "short", "199"), default="primary")
signal = parser.parse_args().signal
data = Path(__file__).resolve().parents[2] / "data"
scene = Path(OUT) / "gaia_dr3_180as.csv"
target = 5477414712199334016
if signal == "short":
    peak = json.loads((data / "search/tic375035131_peaks.json").read_text())["peaks"][1]
    P, t0, T14 = peak["P"], peak["t0"], peak["dur_h"] / 24
    scene = data / "pix/gaia_dr3_180as.csv"
elif signal == "199":
    tic, P, t0, T14 = 199547573, 2.643446, 2813.55397, 1.486 / 24
    target, TMAG_TARGET_TIC = 1642082309271554688, 13.083
    NAMED = {target: "target"}
    scene = data / "secondary/field/gaia199.csv"

WIN_IN=0.4*T14; LOC=(T14,3*T14); MASK=0.75*T14
G=pd.read_csv(scene)
G.loc[G.source_id==target,'tmag']=TMAG_TARGET_TIC
G=G[np.isfinite(G.tmag)].reset_index(drop=True)
it=int(np.where(G.source_id==target)[0][0])
flux=10**(-0.4*(G.tmag.values-TMAG_TARGET_TIC))
tg=G.iloc[it]

def detrend(t,y,intr,win=0.5):
    _,tr=flatten(t[~intr],y[~intr],method='biweight',window_length=win,break_tolerance=0.4,return_trend=True)
    return np.interp(t,t[~intr],tr)

def window_stat(t,y,ph,ok):
    inn=ok&(np.abs(ph)<WIN_IN); loc=ok&(np.abs(ph)>LOC[0])&(np.abs(ph)<LOC[1])
    if inn.sum()<20 or loc.sum()<40: return np.nan,np.nan,inn.sum(),loc.sum()
    sd=1.4826*np.median(np.abs(y[loc]-np.median(y[loc])))
    return y[inn].mean()-y[loc].mean(), sd*np.sqrt(1/inn.sum()+1/loc.sum()), inn.sum(), loc.sum()

def gaia_xy(w,year):
    dt=year-2016.0
    pmra=np.nan_to_num(G.pmra.values); pmde=np.nan_to_num(G.pmdec.values)
    ra=G.ra.values+pmra*dt/3.6e6/np.cos(np.radians(G.dec.values)); de=G.dec.values+pmde*dt/3.6e6
    x,y=w.all_world2pix(ra,de,0); return np.array(x),np.array(y),ra,de

rows=[]; scenes={}
fns=sorted(glob.glob(f'{RAW}/spoc2min/*{tic:016d}*lc.fits'))
if signal != "primary":
    manifest = "spoc.sha256" if signal == "short" else "field/fits.sha256"
    products = (data / "secondary" / manifest).read_text().splitlines()
    if sorted(Path(f).name for f in fns) != sorted(r.split()[1] for r in products):
        raise ValueError(f"Expected the SPOC products listed in {manifest}")
nullofs=np.linspace(0.08,0.92,169)   # phase offsets for empirical null (in units of P)
NUL=[]
for fn in fns:
    h=fits.open(fn); x=h[1].data; H0=h[0].header; H1=h[1].header; ha=h[2].header; apm=h[2].data
    sec=H0['SECTOR']; cam=H0['CAMERA']; ccd=H0['CCD']; crowd=H1['CROWDSAP']; flfr=H1['FLFRCSAP']
    if int(H0["TICID"]) != tic or sec in scenes:
        raise ValueError(f"Unexpected target or duplicate sector in {fn}")
    m=(x['QUALITY']==0)&np.isfinite(x['PDCSAP_FLUX'])&np.isfinite(x['TIME'])&np.isfinite(x['MOM_CENTR1'])&np.isfinite(x['MOM_CENTR2'])&np.isfinite(x['SAP_FLUX'])
    if signal == "short":
        m &= np.abs((x["TIME"] - 2560.94480 + 3.9620626/2) % 3.9620626 - 3.9620626/2) > 0.075
    t=x['TIME'][m]; f=x['PDCSAP_FLUX'][m]/np.nanmedian(x['PDCSAP_FLUX'][m]); sap=x['SAP_FLUX'][m]/np.nanmedian(x['SAP_FLUX'][m])
    c1=x['MOM_CENTR1'][m].astype(float); c2=x['MOM_CENTR2'][m].astype(float)
    ph=((t-t0+P/2)%P)-P/2; intr=np.abs(ph)<MASK
    r=f/detrend(t,f,intr)-1
    r1=c1-detrend(t,c1,intr); r2=c2-detrend(t,c2,intr)
    ok=np.isfinite(r)&np.isfinite(r1)&np.isfinite(r2)
    mad=1.4826*np.median(np.abs(r[ok&~intr])); ok&=np.abs(r)<5*mad          # symmetric flux clipping (flares)
    for rr in (r1,r2):
        md=1.4826*np.median(np.abs(rr[ok&~intr]-np.median(rr[ok&~intr]))); ok&=np.abs(rr-np.median(rr[ok]))<5*md
    d,ed,nin,nloc=window_stat(t,-r,ph,ok)            # in-window PDCSAP depth (positive = dimming)
    d1,e1,_,_=window_stat(t,r1,ph,ok); d2,e2,_,_=window_stat(t,r2,ph,ok)
    if not np.isfinite(d1): print('skip',sec,nin,nloc); continue
    # empirical null for this sector: same statistic at shifted phases
    nl=[]
    for o in nullofs:
        pho=((t-t0-o*P+P/2)%P)-P/2
        okn=ok&(np.abs(ph)>LOC[1])         # exclude real transit and its local baseline from null windows
        a1,_,ni,_=window_stat(t,r1,pho,okn); a2,_,_,_=window_stat(t,r2,pho,okn)
        nl.append((a1,a2))
    NUL.append(np.array(nl))
    # pixel->sky Jacobian at the target (stamp coords = CCD coords - CRVAL1P/2P)
    w=WCS(ha); col0=ha['CRVAL1P']; row0=ha['CRVAL2P']
    px,py=np.median(c1)-col0,np.median(c2)-row0
    a0=np.array(w.all_pix2world(px,py,0)); a1_=np.array(w.all_pix2world(px+1,py,0)); a2_=np.array(w.all_pix2world(px,py+1,0))
    cosd=np.cos(np.radians(a0[1]))
    J=np.array([[(a1_[0]-a0[0])*cosd*3600,(a2_[0]-a0[0])*cosd*3600],[(a1_[1]-a0[1])*3600,(a2_[1]-a0[1])*3600]])  # arcsec/pix
    # rotational-modulation slope: d(centroid)/d(SAP fractional flux) on 2-d high-pass data (empirical c_target - c_ap)
    hp=lambda y: y-detrend(t,y,np.zeros_like(intr),win=2.0)
    s_=hp(sap); s1=hp(c1); s2=hp(c2); okr=ok&~intr&np.isfinite(s_)&np.isfinite(s1)&np.isfinite(s2)
    okr&=np.abs(s_-np.median(s_[okr]))<4*1.4826*np.median(np.abs(s_[okr]-np.median(s_[okr])))   # drop flares
    sl=[]
    for ss in (s1,s2):
        A=np.c_[s_[okr],np.ones(okr.sum())]; cf,res,_,_=np.linalg.lstsq(A,ss[okr],rcond=None)
        sig=np.std(ss[okr]-A@cf); cov=sig**2*np.linalg.inv(A.T@A); sl.append((cf[0],np.sqrt(cov[0,0])))
    ampl=np.std(s_[okr])
    # ---- scene model with the TESS PRF ----
    jd=np.median(t)+2457000; year=2000+(jd-2451545)/365.25
    gx,gy,_,_=gaia_xy(w,year)
    ny,nx=apm.shape
    cmask=(apm&8)>0
    if cmask.sum()==0: cmask=(apm&2)>0
    prfd=PRFDIR+('start_s0001/' if sec<4 else 'start_s0004/')
    prf=TESS_PRF(cam,ccd,sec,gx[it]+col0,gy[it]+row0,localdatadir=prfd)
    Y,X=np.mgrid[0:ny,0:nx]
    near=np.hypot(gx-gx[it],gy-gy[it])<12
    imgs={}
    M=np.zeros((ny,nx))
    for j in np.where(near)[0]:
        im=prf.locate(gx[j],gy[j],stampsize=(ny,nx)); imgs[j]=im; M+=flux[j]*im
    Sap=M[cmask].sum()
    cap=np.array([(X*M)[cmask].sum(),(Y*M)[cmask].sum()])/Sap
    crowd_model=flux[it]*imgs[it][cmask].sum()/Sap
    Dsap=None
    rec=dict(sector=sec,cam=cam,ccd=ccd,crowdsap=crowd,crowd_model=crowd_model,flfrcsap=flfr,n_in=nin,n_loc=nloc,
             depth_win=d,depth_win_err=ed,dx_pix=d1,dy_pix=d2,ex_pix=e1,ey_pix=e2,
             J00=J[0,0],J01=J[0,1],J10=J[1,0],J11=J[1,1],
             slope_x=sl[0][0],slope_x_err=sl[0][1],slope_y=sl[1][0],slope_y_err=sl[1][1],rot_std=ampl,
             mom_med_x=np.median(c1)-col0,mom_med_y=np.median(c2)-row0,cap_x=cap[0],cap_y=cap[1],
             tgt_x=gx[it],tgt_y=gy[it],year=year,napix=int(cmask.sum()))
    # per-source quantities: c_j,ap - c_ap (pixels) and aperture fraction A_j
    src=[]
    for j,im in imgs.items():
        Aj=im[cmask].sum()
        if Aj<1e-7: continue
        cj=np.array([(X*im)[cmask].sum(),(Y*im)[cmask].sum()])/Aj
        src.append((G.source_id[j],cj[0]-cap[0],cj[1]-cap[1],Aj,flux[j]*Aj/Sap))
    rows.append(rec); scenes[sec]=dict(src=src,cmask=cmask,M=M,X=X,Y=Y,prf=prf,gx=gx,gy=gy,w=w,col0=col0,row0=row0,J=J,cap=cap,Sap=Sap,year=year)
    print(f"S{sec:2d} cam{cam}ccd{ccd} ap={cmask.sum()} crowd {crowd:.3f}/model {crowd_model:.3f} depth_win {d*1e6:6.0f}+-{ed*1e6:4.0f} "
          f"dx {d1*1e3:6.2f}+-{e1*1e3:5.2f} dy {d2*1e3:6.2f}+-{e2*1e3:5.2f} mpix | null std {np.nanstd(np.array(nl)[:,0])*1e3:5.2f},{np.nanstd(np.array(nl)[:,1])*1e3:5.2f} "
          f"| MOM-model ({rec['mom_med_x']-cap[0]:+.2f},{rec['mom_med_y']-cap[1]:+.2f}) px",flush=True)

D=pd.DataFrame(rows)
# global in-window depth (PDCSAP, crowding-corrected)
wd=1/D.depth_win_err**2; Dwin=np.sum(D.depth_win*wd)/wd.sum(); eDwin=1/np.sqrt(wd.sum())
print(f'\nGlobal in-window PDCSAP depth (|phase|<{WIN_IN*24:.2f} h, local baseline): {Dwin*1e6:.0f} +- {eDwin*1e6:.0f} ppm')
# sky-frame observed shifts and covariance
obs=[];cov=[]
for _,r in D.iterrows():
    J=np.array([[r.J00,r.J01],[r.J10,r.J11]])
    obs.append(J@np.array([r.dx_pix,r.dy_pix])); cov.append(J@np.diag([r.ex_pix**2,r.ey_pix**2])@J.T)
obs=np.array(obs)*1e3; cov=np.array(cov)*1e6   # mas
# empirical-null scale: per-sector null std / formal error
NULa=np.array(NUL)  # (nsec, noff, 2)
nsd=np.nanstd(NULa,axis=1)
ratio=np.c_[nsd[:,0]/D.ex_pix.values,nsd[:,1]/D.ey_pix.values]
print(f'Empirical-null std / formal error (median over sectors): x {np.median(ratio[:,0]):.2f}, y {np.median(ratio[:,1]):.2f}')
def wmean(obs,cov):
    Ci=np.array([np.linalg.inv(c) for c in cov]); A=Ci.sum(0); b=np.einsum('nij,nj->i',Ci,obs)
    C=np.linalg.inv(A); mu=C@b
    chi=sum((o-mu)@ci@(o-mu) for o,ci in zip(obs,Ci)); return mu,C,chi
mu,C,chi=wmean(obs,cov); dof=2*len(obs)-2; rchi=chi/dof
print(f'\nFormal errors: weighted mean shift dRA*={mu[0]:.2f}+-{np.sqrt(C[0,0]):.2f} mas, dDec={mu[1]:.2f}+-{np.sqrt(C[1,1]):.2f} mas; chi2={chi:.1f}/{dof} (red {rchi:.2f})')
# use empirical-null-scaled per-sector covariance (sector-specific factor, at least 1)
fac=np.maximum(np.sqrt(np.nanmean(ratio**2,axis=1)),1.0)
cov_e=cov*(fac**2)[:,None,None]
mu_e,C_e,chi_e=wmean(obs,cov_e); rchi_e=chi_e/dof; s=np.sqrt(max(rchi_e,1)); C_f=C_e*s**2; cov_f=cov_e*s**2
print(f'Null-scaled errors: mean dRA*={mu_e[0]:.2f}+-{np.sqrt(C_e[0,0]):.2f}, dDec={mu_e[1]:.2f}+-{np.sqrt(C_e[1,1]):.2f} mas; chi2={chi_e:.1f}/{dof} (red {rchi_e:.2f}) -> final scale {s:.2f}')
print(f'FINAL: dRA*={mu_e[0]:.2f}+-{np.sqrt(C_f[0,0]):.2f} mas, dDec={mu_e[1]:.2f}+-{np.sqrt(C_f[1,1]):.2f} mas, corr={C_f[0,1]/np.sqrt(C_f[0,0]*C_f[1,1]):.2f}')
# combined-shift empirical null: weighted mean at each null offset (same weights)
Ci=np.array([np.linalg.inv(c) for c in cov_e])
nm=[]
for k in range(len(nullofs)):
    o=np.array([J_@v for J_,v in zip([np.array([[r.J00,r.J01],[r.J10,r.J11]]) for _,r in D.iterrows()],NULa[:,k,:])])*1e3
    if np.any(~np.isfinite(o)): continue
    nm.append(np.linalg.solve(Ci.sum(0),np.einsum('nij,nj->i',Ci,o)))
nm=np.array(nm)
print(f'Combined-shift null ({len(nm)} phase offsets): std dRA* {nm[:,0].std():.2f} mas, dDec {nm[:,1].std():.2f} mas (vs final errors {np.sqrt(C_f[0,0]):.2f},{np.sqrt(C_f[1,1]):.2f})')

# ---- hypothesis predictions ----
D['Dsap']=Dwin*D.crowdsap
def predict_from_src(sid):
    pr=[];eps=[]
    for k,(_,r) in enumerate(D.iterrows()):
        sc=scenes[r.sector]; hit=[s_ for s_ in sc['src'] if s_[0]==sid]
        if not hit: pr.append([np.nan,np.nan]); eps.append(np.inf); continue
        _,dxp,dyp,Aj,fr=hit[0]
        Ds=r.Dsap
        dpix=-Ds*np.array([dxp,dyp])/(1-Ds)
        pr.append(sc['J']@dpix*1e3); eps.append(Ds/fr)   # eps: eclipse depth source must have
    return np.array(pr),np.array(eps)
def chi2_of(pred,covs):
    okk=np.all(np.isfinite(pred),axis=1)
    return sum((o-p)@np.linalg.inv(c)@(o-p) for o,p,c in zip(obs[okk],pred[okk],covs[okk])),2*okk.sum()
hyp=[]
cand=G[(G.sep<90)|G.source_id.isin(NAMED.keys())]
for g in cand.itertuples():
    pred,eps=predict_from_src(int(g.source_id))
    if np.all(~np.isfinite(pred)): continue
    c2,n=chi2_of(pred,cov_f)
    mp=np.nanmean(pred,axis=0)
    hyp.append(dict(source_id=int(g.source_id),name=NAMED.get(int(g.source_id),''),sep=g.sep,pa=g.pa,tmag=g.tmag,g=g.g,
                    pred_ra_mean=mp[0],pred_de_mean=mp[1],eps_median=np.nanmedian(eps),eps_max=np.nanmax(eps),chi2=c2,npt=n))
Hy=pd.DataFrame(hyp)
c2t=Hy.loc[Hy.name=='target','chi2'].values[0]
Hy['dchi2_vs_target']=Hy.chi2-c2t
Hy['p_abs']=[stats.chi2.sf(c,n) for c,n in zip(Hy.chi2,Hy.npt)]
Hy['sigma_abs']=[stats.norm.isf(max(p,1e-300)/2) for p in Hy.p_abs]   # two-sided Gaussian-equivalent
Hy['sigma_dchi2']=np.sqrt(np.clip(Hy.dchi2_vs_target,0,None))
Hy['physically_possible']=Hy.eps_median<=1
Hy=Hy.sort_values('sep').reset_index(drop=True)
pd.set_option('display.width',250)
print('\nHypothesis tests (chi2 with null-scaled, sqrt(chi2_red)-scaled errors):')
print(Hy.to_string(float_format=lambda v:f'{v:.4g}'))
if signal != "primary":
    expected = 41 if signal == "short" else 24
    if len(D) != expected or D.sector.nunique() != expected:
        raise ValueError(f"Expected {expected} distinct sectors")
    suffix = "375" if signal == "short" else "199"
    Hy.to_csv(Path(OUT) / f"prf{suffix}.csv", index=False)
    # Sufficient inputs for independent depth and centroid sensitivity checks.
    # Limit comparisons to sources measured in all sectors, within 60 arcsec.
    ids = Hy.loc[(Hy.sep <= 60) & (Hy.npt == 2 * expected), "source_id"].to_numpy()
    pred, eps = map(np.array, zip(*(predict_from_src(i) for i in ids)))
    np.savez_compressed(
        Path(OUT) / f"shifts{suffix}.npz",
        source_id=ids, sector=D.sector.to_numpy(),
        depth=D.depth_win.to_numpy(), error=D.depth_win_err.to_numpy(),
        crowd=D.crowdsap.to_numpy(), fraction=D.Dsap.to_numpy() / eps,
        observed_mas=obs, covariance_mas2=cov_f, predicted_mas=pred,
    )
    sys.exit(0)

# predicted per-sector shifts for named sources, saved
P_named={}
for sid,nm_ in NAMED.items():
    pr,eps=predict_from_src(sid); P_named[nm_]=pr
# weighted mean of predictions (same weights as data) for plotting
Ci_f=np.array([np.linalg.inv(c) for c in cov_f])
def wm_pred(pr):
    okk=np.all(np.isfinite(pr),axis=1)
    return np.linalg.solve(Ci_f[okk].sum(0),np.einsum('nij,nj->i',Ci_f[okk],pr[okk]))
pm={k:wm_pred(v) for k,v in P_named.items()}
for k,v in pm.items(): print(f'  weighted-mean predicted shift if source = {k:14s}: dRA*={v[0]:8.2f} dDec={v[1]:8.2f} mas')

# ---- empirical target hypothesis from rotational-modulation slopes ----
emp=[]
for k,(_,r) in enumerate(D.iterrows()):
    sl=np.array([r.slope_x,r.slope_y]); emp.append(r.J.__class__ if False else (np.array([[r.J00,r.J01],[r.J10,r.J11]])@(-r.Dsap*sl))*1e3)
emp=np.array(emp)
c2e,ne=chi2_of(emp,cov_f)
print(f'\nEmpirical target hypothesis (c_t - c_ap from rotation slope): chi2={c2e:.1f}/{ne}; weighted-mean pred {wm_pred(emp)}')
# compare slope vs PRF model (c_t - c_ap)
cmp=[]
for _,r in D.iterrows():
    sc=scenes[r.sector]; hit=[s_ for s_ in sc['src'] if s_[0]==target][0]
    cmp.append((r.sector,r.slope_x,r.slope_x_err,hit[1],r.slope_y,r.slope_y_err,hit[2],r.rot_std))
cmp=np.array(cmp)
print('slope vs PRF model (c_t-c_ap) [pix]: median ratio x %.2f y %.2f ; rms diff x %.3f y %.3f px'%(
    np.median(cmp[:,1]/cmp[:,3]),np.median(cmp[:,4]/cmp[:,6]),np.sqrt(np.mean((cmp[:,1]-cmp[:,3])**2)),np.sqrt(np.mean((cmp[:,4]-cmp[:,6])**2))))

# ---- source-location chi2 map (point source at arbitrary sky offset, no brightness constraint) ----
grid=np.arange(-90,90.1,2.0); CH=np.full((len(grid),len(grid)),np.nan)
cosd=np.cos(np.radians(tg.dec))
pre={}
for _,r in D.iterrows():
    sc=scenes[r.sector]; pre[r.sector]=sc
for iy,yy in enumerate(grid):
    for ix,xx in enumerate(grid):
        ra=tg.ra+xx/3600/cosd; de=tg.dec+yy/3600
        tot=0; ok_=True
        for k,(_,r) in enumerate(D.iterrows()):
            sc=pre[r.sector]; w=sc['w']
            # target pm offset is negligible here (<0.3"); position relative to Gaia 2016 target position
            px_,py_=w.all_world2pix(ra,de,0)
            im=sc['prf'].locate(float(px_),float(py_),stampsize=sc['M'].shape); Aj=im[sc['cmask']].sum()
            if Aj<1e-7: ok_=False; break
            cj=np.array([(sc['X']*im)[sc['cmask']].sum(),(sc['Y']*im)[sc['cmask']].sum()])/Aj
            p=sc['J']@(-r.Dsap*(cj-sc['cap'])/(1-r.Dsap))*1e3
            o=obs[k]-p; tot+=o@np.linalg.inv(cov_f[k])@o
        if ok_: CH[iy,ix]=tot
imin=np.unravel_index(np.nanargmin(CH),CH.shape)
print(f'\nSource-location map: chi2_min={np.nanmin(CH):.1f} at dRA*={grid[imin[1]]:.0f}", dDec={grid[imin[0]]:.0f}"; chi2 at target position {CH[len(grid)//2,len(grid)//2]:.1f}')
dch=CH-np.nanmin(CH)
GX,GY=np.meshgrid(grid,grid)
for lev,lab in ((2.30,'1sig'),(6.18,'2sig'),(11.83,'3sig')):
    inside=dch<lev; print(f'  {lab} region: max distance from target {np.max(np.hypot(GX[inside],GY[inside])):.1f}" ; n cells {inside.sum()}')

D.to_csv(OUT+'centroid_sectors.csv',index=False); Hy.to_csv(OUT+'centroid_hypotheses.csv',index=False)
np.savez(OUT+'centroid_results.npz',obs=obs,cov=cov,cov_f=cov_f,mu=mu_e,C=C_f,sectors=D.sector.values,
         pred_target=P_named['target'],pred_134=P_named['TIC 375035134'],pred_130=P_named['TIC 375035130'],pred_137=P_named['TIC 375035137'],
         pred_emp=emp,grid=grid,chi2map=CH,nullmeans=nm,Dwin=Dwin,eDwin=eDwin,scale=s,fac=fac,cmp=cmp)
json.dump(dict(mu=list(mu_e),C=C_f.tolist(),Dwin=Dwin,eDwin=eDwin,scale=s,chi2=chi_e,dof=dof,nsec=len(D),
               pm={k:list(v) for k,v in pm.items()}),open(OUT+'centroid_summary.json','w'),indent=1)
