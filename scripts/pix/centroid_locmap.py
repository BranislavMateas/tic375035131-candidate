# Fine source-location chi2 map from the 2-min centroid shifts (point source at arbitrary sky offset; PRF-based predictions,
# same observed shifts/covariances and depth as centroid.py). Grid +-15" in 0.5" steps.
import warnings; warnings.filterwarnings("ignore")
import glob,numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from PRF import TESS_PRF
W='/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437'; OUT=W+'/analysis/out/pix/'
TID=5477414712199334016
G=pd.read_csv(OUT+'gaia_dr3_180as.csv'); G.loc[G.source_id==TID,'tmag']=13.4581
G=G[np.isfinite(G.tmag)].reset_index(drop=True); it=int(np.where(G.source_id==TID)[0][0]); tg=G.iloc[it]
flux=10**(-0.4*(G.tmag.values-13.4581)); cosd=np.cos(np.radians(tg.dec))
R=np.load(OUT+'centroid_results.npz'); obs=R['obs']; cov_f=R['cov_f']; Dwin=float(R['Dwin'])
S=pd.read_csv(OUT+'centroid_sectors.csv')
fns={fits.getheader(f)['SECTOR']:f for f in glob.glob(f'{W}/analysis/data/spoc2min/*0000000375035131*lc.fits')}
scn=[]
for _,r in S.iterrows():
    h=fits.open(fns[r.sector]); ha=h[2].header; apm=h[2].data; w=WCS(ha); ny,nx=apm.shape; dt=r.year-2016.0
    ra=G.ra.values+np.nan_to_num(G.pmra.values)*dt/3.6e6/np.cos(np.radians(G.dec.values)); de=G.dec.values+np.nan_to_num(G.pmdec.values)*dt/3.6e6
    gx,gy=w.all_world2pix(ra,de,0); cm=(apm&8)>0; Y,X=np.mgrid[0:ny,0:nx]
    prf=TESS_PRF(r.cam,r.ccd,r.sector,gx[it]+ha['CRVAL1P'],gy[it]+ha['CRVAL2P'],localdatadir=OUT+'prf/'+('start_s0001/' if r.sector<4 else 'start_s0004/'))
    M=sum(flux[j]*prf.locate(gx[j],gy[j],stampsize=(ny,nx)) for j in np.where(np.hypot(gx-gx[it],gy-gy[it])<12)[0])
    cap=np.array([(X*M)[cm].sum(),(Y*M)[cm].sum()])/M[cm].sum()
    # target position at sector epoch, as offset from Gaia 2016 position (pm), so grid is relative to the target at each epoch
    scn.append(dict(w=w,prf=prf,cm=cm,X=X,Y=Y,cap=cap,shape=(ny,nx),J=np.array([[r.J00,r.J01],[r.J10,r.J11]]),Ds=Dwin*r.crowdsap,
                    tra=ra[it],tde=de[it],Ci=np.linalg.inv(cov_f[len(scn)])))
g=np.arange(-15,15.01,0.5); CH=np.zeros((len(g),len(g)))
for iy,yy in enumerate(g):
    for ix,xx in enumerate(g):
        tot=0
        for k,sc in enumerate(scn):
            px,py=sc['w'].all_world2pix(sc['tra']+xx/3600/cosd,sc['tde']+yy/3600,0)
            im=sc['prf'].locate(float(px),float(py),stampsize=sc['shape']); A=im[sc['cm']].sum()
            cj=np.array([(sc['X']*im)[sc['cm']].sum(),(sc['Y']*im)[sc['cm']].sum()])/A
            p=sc['J']@(-sc['Ds']*(cj-sc['cap'])/(1-sc['Ds']))*1e3; o=obs[k]-p; tot+=o@sc['Ci']@o
        CH[iy,ix]=tot
GX,GY=np.meshgrid(g,g); d=CH-CH.min(); i=np.unravel_index(np.argmin(CH),CH.shape)
print(f'chi2_min={CH.min():.2f} ({2*len(scn)-2} dof) at dRA*={g[i[1]]:+.1f}", dDec={g[i[0]]:+.1f}" (offset {np.hypot(g[i[1]],g[i[0]]):.1f}"); dchi2 at target={d[len(g)//2,len(g)//2]:.2f}')
for lev,lab in ((2.30,'68.3%'),(6.18,'95.4%'),(11.83,'99.73%')):
    m=d<lev; print(f'  {lab} region (dchi2<{lev}): max distance from target {np.hypot(GX[m],GY[m]).max():.1f}"; extent dRA* {GX[m].min():+.1f}..{GX[m].max():+.1f}, dDec {GY[m].min():+.1f}..{GY[m].max():+.1f}; touches grid edge: {bool(m[0].any() or m[-1].any() or m[:,0].any() or m[:,-1].any())}')
np.savez(OUT+'centroid_locmap_fine.npz',g=g,CH=CH)
