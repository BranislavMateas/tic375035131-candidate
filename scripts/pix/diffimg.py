# Stacked sky-frame difference image of TIC 375035131 from TESS-SPOC FFI target pixel files (32 sectors, S1-S69),
# plus a joint multi-sector PRF fit of the per-sector difference images for the location of the transit source.
# Usage: python diffimg.py <tpf_dir>
import warnings; warnings.filterwarnings("ignore")
import glob,sys,json,numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from wotan import flatten
from PRF import TESS_PRF

from pix_paths import OUT
PRFDIR=OUT+'prf/'
TPF=sys.argv[1]
CLIP=float(sys.argv[2]) if len(sys.argv)>2 else np.inf   # mask sector-pixels with |D/sigma_null|>CLIP (uniform rule)
SUF='' if not np.isfinite(CLIP) else f'_clip{CLIP:g}'
NCLIP=[]
P=3.962060; t0=2291.52385; T14=2.27/24; WIN_IN=0.4*T14; LOC=(T14,3*T14); MASK=0.75*T14
TMAG_T=13.4581; TID=5477414712199334016
G=pd.read_csv(OUT+'gaia_dr3_180as.csv'); G.loc[G.source_id==TID,'tmag']=TMAG_T
G=G[np.isfinite(G.tmag)].reset_index(drop=True); it=int(np.where(G.source_id==TID)[0][0]); tg=G.iloc[it]
flux=10**(-0.4*(G.tmag.values-TMAG_T)); cosd=np.cos(np.radians(tg.dec))
rng=np.random.default_rng(42)
nullofs=np.linspace(0.1,0.9,81)

def stat(R,ph,ok):
    inn=ok&(np.abs(ph)<WIN_IN); loc=ok&(np.abs(ph)>LOC[0])&(np.abs(ph)<LOC[1])
    if inn.sum()<3 or loc.sum()<6: return None
    return R[loc].mean(0)-R[inn].mean(0)      # positive = dimming in transit

def gaia_xy(w,year):
    dt=year-2016.0; pmra=np.nan_to_num(G.pmra.values); pmde=np.nan_to_num(G.pmdec.values)
    ra=G.ra.values+pmra*dt/3.6e6/np.cos(np.radians(G.dec.values)); de=G.dec.values+pmde*dt/3.6e6
    x,y=w.all_world2pix(ra,de,0); return np.array(x),np.array(y)

SEC=[]
for fn in sorted(glob.glob(TPF+'/*_tp.fits')):
    h=fits.open(fn); x=h[1].data; H0=h[0].header; ha=h[2].header
    sec=H0['SECTOR']; cam=H0['CAMERA']; ccd=H0['CCD']
    Fx=x['FLUX'].astype(float); t=x['TIME']
    ok=np.isfinite(t)&(x['QUALITY']==0)&np.all(np.isfinite(Fx),axis=(1,2))
    t=t[ok]; Fx=Fx[ok]; ny,nx=Fx.shape[1:]
    ph=((t-t0+P/2)%P)-P/2; intr=np.abs(ph)<MASK
    R=np.zeros_like(Fx)
    for j in range(ny):
        for i in range(nx):
            y=Fx[:,j,i]
            _,tr=flatten(t[~intr],y[~intr]+1e4,method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
            R[:,j,i]=y+1e4-np.interp(t,t[~intr],tr)
    good=np.all(np.isfinite(R),axis=(1,2))
    D=stat(R,ph,good)
    if D is None: print('skip',sec); continue
    nl=[]
    for o in nullofs:
        pho=((t-t0-o*P+P/2)%P)-P/2; d_=stat(R,pho,good&(np.abs(ph)>LOC[1]))
        if d_ is not None: nl.append(d_)
    nl=np.array(nl); sig=np.std(nl,axis=0)            # empirical per-pixel noise of the statistic
    bad=np.abs(D/sig)>CLIP; NCLIP.append((sec,int(bad.sum()),np.round((D/sig)[bad],1).tolist())); sig=np.where(bad,np.inf,sig)
    # scene model (PRF) and target flux scale from out-of-transit mean image
    w=WCS(ha); col0=ha['CRVAL1P']; row0=ha['CRVAL2P']
    year=2000+(np.median(t)+2457000-2451545)/365.25
    gx,gy=gaia_xy(w,year)
    prf=TESS_PRF(cam,ccd,sec,gx[it]+col0,gy[it]+row0,localdatadir=PRFDIR+('start_s0001/' if sec<4 else 'start_s0004/'))
    M=np.zeros((ny,nx))
    for j in np.where(np.hypot(gx-gx[it],gy-gy[it])<14)[0]: M+=flux[j]*prf.locate(gx[j],gy[j],stampsize=(ny,nx))
    O=np.nanmedian(Fx[~intr],axis=0)
    A=np.c_[M.ravel(),np.ones(M.size)]; (s,b),*_=np.linalg.lstsq(A,O.ravel(),rcond=None)
    resid_frac=np.sqrt(np.mean((O.ravel()-A@[s,b])**2))/O.max()
    SEC.append(dict(sec=sec,cam=cam,ccd=ccd,D=D/s,sig=sig/s,w=w,prf=prf,shape=(ny,nx),Ft=s,bkg=b,year=year,nnull=len(nl),
                    n_in=int((good&(np.abs(ph)<WIN_IN)).sum()),scene_rms=resid_frac,gx=gx,gy=gy))
    tp=np.unravel_index(np.argmax(prf.locate(gx[it],gy[it],stampsize=(ny,nx))),(ny,nx))
    print(f'S{sec:2d} cad {np.median(np.diff(t))*1440:4.1f} min n_in {SEC[-1]["n_in"]:4d} Ft {s:7.1f} e/s scene rms/peak {resid_frac:.3f} '
          f'target-px D {D[tp]/s*1e6:6.0f} ppm +- {sig[tp]/s*1e6:5.0f} (null n={len(nl)})',flush=True)

# ---------- stacked sky-frame map ----------
B=4.0; Rm=100.0; nb=int(2*Rm/B); NSUB=11
def sector_maps(S):
    ny,nx=S['shape']; Y,X=np.mgrid[0:ny,0:nx]; w=S['w']
    dt=S['year']-2016.0
    tra=tg.ra+np.nan_to_num(tg.pmra)*dt/3.6e6/cosd; tde=tg.dec+np.nan_to_num(tg.pmdec)*dt/3.6e6
    sw=np.zeros((nb,nb)); swv=np.zeros((nb,nb)); sw2=np.zeros((nb,nb))
    v=S['D'].ravel(); wt=1/S['sig'].ravel()**2; v=np.where(np.isfinite(S['sig'].ravel()),v,0.0)
    subs=(np.arange(NSUB)+0.5)/NSUB-0.5
    cnt=np.zeros((nb,nb,v.size))
    for sx in subs:
        for sy in subs:
            a,d=w.all_pix2world(X.ravel()+sx,Y.ravel()+sy,0)
            ux=((a-tra)*cosd*3600+Rm)/B; uy=((d-tde)*3600+Rm)/B
            k=(ux>=0)&(ux<nb)&(uy>=0)&(uy<nb)
            np.add.at(cnt,(uy[k].astype(int),ux[k].astype(int),np.where(k)[0]),1.0/NSUB**2)
    # phi = fraction of pixel p falling in bin; weighted mean with weights phi*w
    swv=np.einsum('yxp,p->yx',cnt,wt*v); sw=np.einsum('yxp,p->yx',cnt,wt); sw2=np.einsum('yxp,p->yx',cnt**2,wt)
    return swv,sw,sw2
MAPS=[sector_maps(S) for S in SEC]
def combine(idx):
    swv=sum(MAPS[i][0] for i in idx); sw=sum(MAPS[i][1] for i in idx); sw2=sum(MAPS[i][2] for i in idx)
    Mn=swv/np.where(sw>0,sw,np.nan); Er=np.sqrt(sw2)/np.where(sw>0,sw,np.nan); return Mn,Er,Mn/Er
Mn,Er,Z=combine(range(len(SEC)))
cen=(np.arange(nb)+0.5)*B-Rm; GX,GY=np.meshgrid(cen,cen)
def peak(Z):
    Zc=np.where(np.isfinite(Z),Z,-1e9); iy,ix=np.unravel_index(np.argmax(Zc),Z.shape); return GX[iy,ix],GY[iy,ix],Z[iy,ix]
def snr_centroid(Z,cx,cy):
    sel=(Z>0)&np.isfinite(Z)&(np.hypot(GX-cx,GY-cy)<42)    # positive-SNR bins within 42" (2 TESS pixels) of (cx,cy)
    wz=np.where(sel,Z,0); return np.sum(wz*GX)/wz.sum(),np.sum(wz*GY)/wz.sum()
pkx,pky,pkz=peak(Z); scx,scy=snr_centroid(Z,pkx,pky)
bs=[];bp=[]
for _ in range(500):
    idx=rng.integers(0,len(SEC),len(SEC)); _,_,Zb=combine(idx); bs.append(snr_centroid(Zb,pkx,pky)); bp.append(peak(Zb))
bs=np.array(bs); bp=np.array(bp)
r0=np.hypot(GX,GY)
print('clipped sector-pixels:',[c for c in NCLIP if c[1]>0],'total',sum(c[1] for c in NCLIP),'of',sum(S['D'].size for S in SEC))
print(f'\nStack of {len(SEC)} sectors: peak SNR {pkz:.1f} at dRA*={pkx:+.0f}", dDec={pky:+.0f}" (sep {np.hypot(pkx,pky):.0f}"; bin {B}")')
print(f'SNR-weighted centroid (Z>0 within 42" of peak): dRA*={scx:+.1f}", dDec={scy:+.1f}" (offset {np.hypot(scx,scy):.1f}") ; '
      f'bootstrap over sectors (500, fixed region): std {bs[:,0].std():.1f}", {bs[:,1].std():.1f}"')
print(f'Bootstrap peak location: median offset from target {np.median(np.hypot(bp[:,0],bp[:,1])):.1f}", 95th pct {np.percentile(np.hypot(bp[:,0],bp[:,1]),95):.1f}"; peak SNR median {np.median(bp[:,2]):.1f}')
print(f'Map value at target bin {Mn[r0<4].mean()*1e6:.0f} ppm (SNR {Z[r0<4].mean():.1f})')

# ---------- joint PRF fit of the per-sector difference images ----------
gpos=np.arange(-90,90.01,1.5); CH=np.full((len(gpos),len(gpos)),np.nan); AMP=np.full_like(CH,np.nan)
dvec=[np.where(np.isfinite(S['sig'].ravel()),S['D'].ravel(),0.0) for S in SEC]; ivar=[1/S['sig'].ravel()**2 for S in SEC]
def model_source(ra0,de0,pmra=0.0,pmdec=0.0):
    pmra=float(np.nan_to_num(pmra)); pmdec=float(np.nan_to_num(pmdec))
    cd=np.cos(np.radians(de0))
    out=[]
    for S in SEC:
        dt=S['year']-2016.0
        ra=ra0+pmra*dt/3.6e6/cd; de=de0+pmdec*dt/3.6e6
        px,py=S['w'].all_world2pix(ra,de,0); out.append(S['prf'].locate(float(px),float(py),stampsize=S['shape']).ravel())
    return out
def model_at(xa,ya):
    # Free sky offset relative to the target, co-moving with the target's Gaia DR3 proper motion.
    return model_source(tg.ra+xa/3600/cosd,tg.dec+ya/3600,tg.pmra,tg.pmdec)
def chi_amp(mods):
    num=sum(np.sum(m*d*iv) for m,d,iv in zip(mods,dvec,ivar)); den=sum(np.sum(m*m*iv) for m,iv in zip(mods,ivar))
    a=num/den if den>0 else 0.0
    c=sum(np.sum((d-a*m)**2*iv) for m,d,iv in zip(mods,dvec,ivar)); return c,a,1/np.sqrt(den) if den>0 else np.inf
chi0=sum(np.sum(d*d*iv) for d,iv in zip(dvec,ivar)); ndat=sum(int(np.isfinite(S['sig']).sum()) for S in SEC)
for iy,yy in enumerate(gpos):
    for ix,xx in enumerate(gpos):
        c,a,_=chi_amp(model_at(xx,yy)); CH[iy,ix]=c; AMP[iy,ix]=a
imn=np.unravel_index(np.nanargmin(CH),CH.shape); bx,by=gpos[imn[1]],gpos[imn[0]]
# refine around the minimum on a fine grid
fg=np.arange(-6,6.01,0.25); CF=np.full((len(fg),len(fg)),np.nan)
for iy,yy in enumerate(fg):
    for ix,xx in enumerate(fg):
        CF[iy,ix]=chi_amp(model_at(bx+xx,by+yy))[0]
jm=np.unravel_index(np.nanargmin(CF),CF.shape); fx,fy=bx+fg[jm[1]],by+fg[jm[0]]
cmin,amin,eamin=chi_amp(model_at(fx,fy))
red=cmin/(ndat-3); sc=max(red,1.0)
FX,FY=np.meshgrid(bx+fg,by+fg); dC=(CF-cmin)/sc
in1=dC<2.30
ctarget,atarget,eatarget=chi_amp(model_at(0,0))
print(f'\nJoint PRF fit ({len(SEC)} sectors, {ndat} pixels): best source position dRA*={fx:+.2f}", dDec={fy:+.2f}" (offset {np.hypot(fx,fy):.2f}"); '
      f'amplitude {amin*1e6:.0f}+-{eamin*1e6*np.sqrt(sc):.0f} ppm of target flux; chi2_min={cmin:.1f}/{ndat-3} (red {red:.3f}); no-signal chi2={chi0:.1f} (dchi2={chi0-cmin:.1f})')
print(f'  1-sigma region (dchi2<2.30, errors scaled by red chi2 if >1): dRA* {FX[in1].min():+.1f}..{FX[in1].max():+.1f}", dDec {FY[in1].min():+.1f}..{FY[in1].max():+.1f}"')
# Fisher-like 1-sigma from curvature: fit paraboloid to dC near minimum
sel=dC<9
Aq=np.c_[FX[sel]**2,FY[sel]**2,FX[sel]*FY[sel],FX[sel],FY[sel],np.ones(sel.sum())]
q,*_=np.linalg.lstsq(Aq,dC[sel],rcond=None)
Hm=np.array([[2*q[0],q[2]],[q[2],2*q[1]]]); Cpos=2*np.linalg.inv(Hm)
print(f'  position covariance (paraboloid): sigma_RA* {np.sqrt(Cpos[0,0]):.2f}", sigma_Dec {np.sqrt(Cpos[1,1]):.2f}", corr {Cpos[0,1]/np.sqrt(Cpos[0,0]*Cpos[1,1]):.2f}')
print(f'  at target position: dchi2={(ctarget-cmin)/sc:.2f}, amplitude {atarget*1e6:.0f}+-{eatarget*1e6*np.sqrt(sc):.0f} ppm')
named={'TIC 375035134':5477414677839595776,'TIC 375035130':5477414673543374976,'TIC 375035137':5477414677839595136}
res_named={}
for nm,sid in named.items():
    g=G[G.source_id==sid].iloc[0]; xa=(g.ra-tg.ra)*cosd*3600; ya=(g.dec-tg.dec)*3600
    c,a,ea=chi_amp(model_source(g.ra,g.dec,g.pmra,g.pmdec))
    from scipy import stats
    dc=(c-cmin)/sc; res_named[nm]=dict(dchi2=dc,amp=a,eamp=ea*np.sqrt(sc),sigma=stats.norm.isf(stats.chi2.sf(dc,2)/2))
    print(f'  source = {nm} ({xa:+.1f}",{ya:+.1f}"): dchi2={dc:.1f} (2 dof -> {res_named[nm]["sigma"]:.1f} sigma), implied amplitude {a*1e6:.0f} ppm of target flux '
          f'-> eclipse depth of that star {a*1e6/10**(-0.4*(g.tmag-TMAG_T))/1e4:.2f} %')
np.savez(OUT+f'diffimg_results{SUF}.npz',Mn=Mn,Er=Er,Z=Z,B=B,Rm=Rm,cen=cen,bs=bs,bp=bp,gpos=gpos,CH=CH,AMP=AMP,fg=fg,CF=CF,best=[fx,fy],Cpos=Cpos,
         sc=sc,cmin=cmin,peak=[pkx,pky,pkz],snrc=[scx,scy],nsec=len(SEC),sectors=[S['sec'] for S in SEC])
pd.DataFrame([{k:v for k,v in S.items() if k in('sec','cam','ccd','Ft','bkg','year','nnull','n_in','scene_rms')} for S in SEC]).to_csv(OUT+f'diffimg_sectors{SUF}.csv',index=False)
json.dump(dict(peak=[pkx,pky,pkz],snrc=[scx,scy],snrc_bs_std=[bs[:,0].std(),bs[:,1].std()],best=[fx,fy],Cpos=Cpos.tolist(),amp=[amin,eamin*np.sqrt(sc)],
               redchi=red,dchi2_target=(ctarget-cmin)/sc,named=res_named,nsec=len(SEC)),open(OUT+f'diffimg_summary{SUF}.json','w'),indent=1,default=float)
