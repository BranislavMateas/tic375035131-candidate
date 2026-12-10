# Diagnostic: per-sector difference-image values at the secondary stack feature (~(-55",-80")) and at the target.
import warnings; warnings.filterwarnings("ignore")
import glob,sys,numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from wotan import flatten
TPF=sys.argv[1]; P=3.962060; t0=2291.52385; T14=2.27/24; WIN_IN=0.4*T14; LOC=(T14,3*T14); MASK=0.75*T14
ra0,de0=99.647286,-62.560481; cosd=np.cos(np.radians(de0))
pts={'target':(0,0),'feature':(-55,-80),'T14.9 star':(-39.8,-101.7)}
def stat(R,ph,ok):
    inn=ok&(np.abs(ph)<WIN_IN); loc=ok&(np.abs(ph)>LOC[0])&(np.abs(ph)<LOC[1])
    return R[loc].mean(0)-R[inn].mean(0)
rows=[]
for fn in sorted(glob.glob(TPF+'/*_tp.fits')):
    h=fits.open(fn); x=h[1].data; sec=h[0].header['SECTOR']; w=WCS(h[2].header)
    Fx=x['FLUX'].astype(float); t=x['TIME']; ok=np.isfinite(t)&(x['QUALITY']==0)&np.all(np.isfinite(Fx),axis=(1,2)); t=t[ok]; Fx=Fx[ok]
    ph=((t-t0+P/2)%P)-P/2; intr=np.abs(ph)<MASK; ny,nx=Fx.shape[1:]
    out=[sec]
    for k,(dx,dy) in pts.items():
        px,py=w.all_world2pix(ra0+dx/3600/cosd,de0+dy/3600,0); i,j=int(round(float(px))),int(round(float(py)))
        if not(0<=i<nx and 0<=j<ny): out+= [np.nan,np.nan,np.nan]; continue
        y=Fx[:,j,i]; _,tr=flatten(t[~intr],y[~intr]+1e4,method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
        r=y+1e4-np.interp(t,t[~intr],tr); g=np.isfinite(r)
        d=stat(r,ph,g); nl=[stat(r,((t-t0-o*P+P/2)%P)-P/2,g&(np.abs(ph)>LOC[1])) for o in np.linspace(0.1,0.9,81)]
        out+=[d/np.std(nl), np.median(y), min(px,nx-1-px,py,ny-1-py)]
    rows.append(out)
    print(f"S{sec:2d} "+'  '.join(f'{k}: z={out[1+3*n]:+.1f} med={out[2+3*n]:.0f} edge={out[3+3*n]:.1f}' for n,k in enumerate(pts)),flush=True)
A=np.array(rows)
for n,k in enumerate(pts):
    z=A[:,1+3*n]; z=z[np.isfinite(z)]; print(f'{k}: n={len(z)} sum z/sqrt(n)={z.sum()/np.sqrt(len(z)):.2f}  median z={np.median(z):.2f}  max z={z.max():.1f}')
