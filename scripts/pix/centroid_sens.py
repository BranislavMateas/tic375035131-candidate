# Sensitivity of the centroid hypothesis tests (centroid.py) to: PSF model (TESS PRF vs pixel-integrated Gaussian, sigma 0.6-0.8 px),
# adopted depth (x0.75, x1.25), and an added per-sector PRF-model systematic (0.07 px in c_j,ap - c_ap, from the rotation-slope check).
import warnings; warnings.filterwarnings("ignore")
import glob,numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr
from scipy import stats
from PRF import TESS_PRF
from pix_paths import RAW, OUT
TID=5477414712199334016
# Every star to which TRICERATOPS assigns an eclipse no deeper than 100% (tric/stars.csv).
NAMED={TID:'target',5477414677839595776:'TIC 375035134',5477414673543374976:'TIC 375035130',5477414677839595136:'TIC 375035137',
       5477414776622603904:'TIC 737169488',5477413917629105408:'TIC 375035144'}
G=pd.read_csv(OUT+'gaia_dr3_180as.csv'); G.loc[G.source_id==TID,'tmag']=13.4581
G=G[np.isfinite(G.tmag)].reset_index(drop=True); it=int(np.where(G.source_id==TID)[0][0])
flux=10**(-0.4*(G.tmag.values-13.4581))
R=np.load(OUT+'centroid_results.npz'); obs=R['obs']; cov_f=R['cov_f']; Dwin=float(R['Dwin'])
S=pd.read_csv(OUT+'centroid_sectors.csv')
fns={fits.getheader(f)['SECTOR']:f for f in glob.glob(f'{RAW}/spoc2min/*0000000375035131*lc.fits')}
def gauss_img(x0,y0,ny,nx,s):
    Y,X=np.mgrid[0:ny,0:nx]
    return (ndtr((X+0.5-x0)/s)-ndtr((X-0.5-x0)/s))*(ndtr((Y+0.5-y0)/s)-ndtr((Y-0.5-y0)/s))
scn=[]
for _,r in S.iterrows():
    h=fits.open(fns[r.sector]); ha=h[2].header; apm=h[2].data; w=WCS(ha); ny,nx=apm.shape
    dt=r.year-2016.0
    ra=G.ra.values+np.nan_to_num(G.pmra.values)*dt/3.6e6/np.cos(np.radians(G.dec.values)); de=G.dec.values+np.nan_to_num(G.pmdec.values)*dt/3.6e6
    gx,gy=w.all_world2pix(ra,de,0); cm=(apm&8)>0
    prf=TESS_PRF(r.cam,r.ccd,r.sector,gx[it]+ha['CRVAL1P'],gy[it]+ha['CRVAL2P'],localdatadir=OUT+'prf/'+('start_s0001/' if r.sector<4 else 'start_s0004/'))
    scn.append(dict(gx=gx,gy=gy,cm=cm,shape=(ny,nx),prf=prf,J=np.array([[r.J00,r.J01],[r.J10,r.J11]]),Dsap=Dwin*r.crowdsap))
def preds(psf,dscale=1.0):
    out={k:[] for k in NAMED}; dpix={k:[] for k in NAMED}; caps=[]
    for sc in scn:
        ny,nx=sc['shape']; Y,X=np.mgrid[0:ny,0:nx]; near=np.where(np.hypot(sc['gx']-sc['gx'][it],sc['gy']-sc['gy'][it])<12)[0]
        imgs={j:(sc['prf'].locate(sc['gx'][j],sc['gy'][j],stampsize=(ny,nx)) if psf=='prf' else gauss_img(sc['gx'][j],sc['gy'][j],ny,nx,psf)) for j in near}
        M=sum(flux[j]*imgs[j] for j in near); cm=sc['cm']
        cap=np.array([(X*M)[cm].sum(),(Y*M)[cm].sum()])/M[cm].sum()
        Ds=sc['Dsap']*dscale; caps.append(cap)
        for sid in NAMED:
            j=int(np.where(G.source_id==sid)[0][0]); im=imgs[j]; A=im[cm].sum()
            cj=np.array([(X*im)[cm].sum(),(Y*im)[cm].sum()])/A
            out[sid].append(sc['J']@(-Ds*(cj-cap)/(1-Ds))*1e3); dpix[sid].append(cj-cap)
    preds.caps=np.array(caps)
    return {k:np.array(v) for k,v in out.items()},{k:np.array(v) for k,v in dpix.items()}
def chi2(pred,covs): return sum((o-p)@np.linalg.inv(c)@(o-p) for o,p,c in zip(obs,pred,covs))
def modelcov(sig_px,dscale=1.0):
    # add per-sector isotropic model systematic sig_px (pixels) in c_j,ap - c_ap -> mas
    return np.array([c+(sc['J']@np.eye(2)@sc['J'].T)*(sc['Dsap']*dscale*sig_px*1e3)**2 for c,sc in zip(cov_f,scn)])
rows=[]
standard = [('PRF (baseline)','prf',1,0),('PRF, depth x0.75','prf',0.75,0),('PRF, depth x1.25','prf',1.25,0),
            ('PRF + 0.07 px model syst.','prf',1,0.07),('PRF, depth x0.75 + 0.07 px syst.','prf',0.75,0.07),
            ('Gaussian sigma=0.6 px',0.6,1,0),('Gaussian sigma=0.7 px',0.7,1,0),('Gaussian sigma=0.8 px',0.8,1,0)]
combined = [('Gaussian sigma=0.8 px, depth x0.75',0.8,0.75,0),
            ('Gaussian sigma=0.8 px, depth x0.75 + 0.07 px syst.',0.8,0.75,0.07)]
for lab,psf,ds,sp in standard + combined:
    pr,dp=preds(psf,ds); cv=modelcov(sp,ds) if sp>0 else cov_f
    c0=chi2(pr[TID],cv); n=2*len(obs)
    dm=preds.caps-np.c_[S.mom_med_x,S.mom_med_y]
    row=dict(case=lab,chi2_target=c0,mom_rms_px=np.sqrt(np.mean(dm**2)),mom_mean_x=dm[:,0].mean(),mom_mean_y=dm[:,1].mean())
    for sid,nm in NAMED.items():
        if sid==TID: continue
        c=chi2(pr[sid],cv); row[nm+' dchi2']=c-c0; row[nm+' sigma_abs']=stats.norm.isf(stats.chi2.sf(c,n)/2)
        row[nm+' |c_j-c_ap| med px']=np.median(np.hypot(dp[sid][:,0],dp[sid][:,1]))
    rows.append(row)
T=pd.DataFrame(rows); pd.set_option('display.width',250)
print(T.to_string(float_format=lambda v:f'{v:.2f}'))
T.to_csv(OUT+'centroid_sensitivity.csv',index=False)
