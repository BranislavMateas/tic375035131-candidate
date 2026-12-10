"""Out-of-sample test for TIC 375035131 with a random-ephemeris null.
Data: SPOC 2-min PDCSAP, sectors >= 87 only (never used in the search).
Detrending is BLIND (no transit mask), so the signal and every null trial are treated identically.
Signal: weighted box depth within |phase| < 0.4*T14 at the ephemeris predicted from the FFI search data (S1-69).
Null: the same statistic for many random ephemerides with P' in 3-5 d (close to P, so the number of in-transit points
and hence the null variance is comparable), random epoch, excluding P' within 2% of P, 4P/5, 5P/4 and of
integer and half-integer multiples of P_rot. Both raw depth and SNR (depth/white error) are compared;
the empirical p-value is the fraction of null trials >= observed.
Usage: python oos_random_ephem.py DATA_DIR OUT_DIR P T0 T14_h [method]"""
import warnings; warnings.filterwarnings("ignore")
import sys, glob, json, numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from wotan import flatten
ddir,out,P,T0,T14h=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5])
method=sys.argv[6] if len(sys.argv)>6 else 'pw_bw03'
T14=T14h/24; Prot=0.928
def prewhiten(t,r,maxit=5,thr=0.03):          # as in the search pipeline (search.py)
    for it in range(maxit):
        fr,pw=LombScargle(t,r).autopower(minimum_frequency=0.5,maximum_frequency=20,samples_per_peak=5)
        i=np.argmax(pw)
        if pw[i]<thr: break
        X=[np.ones_like(t)]
        for h in (1,2,3): X+=[np.sin(2*np.pi*h*fr[i]*t),np.cos(2*np.pi*h*fr[i]*t)]
        X=np.array(X).T; c,*_=np.linalg.lstsq(X,r,rcond=None); r=r-X@c+c[0]
    return r
T=[];F=[];W=[]
for fn in sorted(glob.glob(f'{ddir}/*0000000375035131*lc.fits')):
    h=fits.open(fn); sec=h[0].header['SECTOR']
    if sec<87: continue
    x=h[1].data; m=(x['QUALITY']==0)&np.isfinite(x['PDCSAP_FLUX'])&np.isfinite(x['TIME'])
    t=np.array(x['TIME'][m],float); f=np.array(x['PDCSAP_FLUX'][m],float); f/=np.median(f)
    if method=='pw_bw03':
        r=prewhiten(t,f-1)+1; r=flatten(t,r,method='biweight',window_length=0.3,break_tolerance=0.4)-1
    else:
        r=flatten(t,f,method='biweight',window_length=0.5,break_tolerance=0.4)-1
    ok=np.isfinite(r); mad=1.4826*np.median(np.abs(r[ok])); ok&=np.abs(r)<5*mad
    T.append(t[ok]);F.append(r[ok]);W.append(np.full(ok.sum(),1/mad**2))
t=np.concatenate(T);f=np.concatenate(F);w=np.concatenate(W); wf=w*f
def depth(P_,T0_):
    m=np.abs(((t-T0_+P_/2)%P_)-P_/2)<0.4*T14
    return -wf[m].sum()/w[m].sum(), 1/np.sqrt(w[m].sum()), m.sum()
d,e,n=depth(P,T0)
rng=np.random.default_rng(42); N=20000; nul=[]; nsn=[]
bad=[P,0.8*P,1.25*P]+[Prot*k/2 for k in range(1,25)]
while len(nul)<N:
    Pp=rng.uniform(3,5)
    if any(abs(Pp/b-1)<0.02 for b in bad): continue
    a,b_,_=depth(Pp,rng.uniform(t.min(),t.min()+Pp)); nul.append(a); nsn.append(a/b_)
nul=np.array(nul); nsn=np.array(nsn); k=int(np.sum(nul>=d)); ks=int(np.sum(nsn>=d/e))
res=dict(method=method,n_points=int(len(t)),depth_ppm=d*1e6,white_err_ppm=e*1e6,n_in=int(n),
         null_n=N,null_mean_ppm=float(nul.mean()*1e6),null_std_ppm=float(nul.std()*1e6),null_max_ppm=float(nul.max()*1e6),
         sigma_emp=float((d-nul.mean())/nul.std()),n_null_ge_obs=k,p_emp=(k+1)/(N+1),
         snr_obs=float(d/e),snr_null_mean=float(nsn.mean()),snr_null_std=float(nsn.std()),n_null_snr_ge_obs=ks,p_emp_snr=(ks+1)/(N+1),
         sigma_emp_snr=float((d/e-nsn.mean())/nsn.std()),
         null_quantiles_ppm={q:float(np.quantile(nul,q)*1e6) for q in (0.5,0.9,0.99,0.999,0.9999)})
json.dump(res,open(f'{out}/oos_random_ephem_{method}.json','w'),indent=1); print(json.dumps(res,indent=1))
