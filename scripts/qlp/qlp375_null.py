"""QLP detection of TIC 375035131 with a fully re-detrended empirical null:
for every null phase the transit-masked detrending is redone with the mask moved to that phase,
so signal and null are treated identically. Uses QLP files cached by qlp375.py.
Usage: python qlp375_null.py OUTDIR NPROC"""
import warnings; warnings.filterwarnings("ignore")
import sys, json, hashlib, numpy as np
from pathlib import Path
from astropy.io import fits
from wotan import flatten
from multiprocessing import Pool
T14=2.27/24
out=sys.argv[1]; nproc=int(sys.argv[2])
# ephemeris: default = all-data ephemeris; for the retrospective test pass the fitted FFI (S1-69) ephemeris
P=float(sys.argv[3]) if len(sys.argv)>3 else 3.962060
t0=float(sys.argv[4]) if len(sys.argv)>4 else 2291.52385
tag=sys.argv[5] if len(sys.argv)>5 else ''
D=[]
manifest = Path(__file__).resolve().parents[2] / "data/secondary/qlp.sha256"
for line in manifest.read_text().splitlines():
    digest, key = line.split()
    fn = Path(out) / f"qlp_{key.split('/')[3]}.fits"
    if hashlib.sha256(fn.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected QLP file {fn}")
    with fits.open(fn) as h:
        x = h[1].data
        sec = h[0].header['SECTOR']
        col = 'KSPSAP_FLUX' if 'KSPSAP_FLUX' in x.columns.names else 'DET_FLUX'
        m = np.isfinite(x['TIME']) & np.isfinite(x[col]) & (x['QUALITY'] == 0)
        t, f = np.array(x['TIME'][m], float), np.array(x[col][m], float)
        D.append((sec, t, f/np.nanmedian(f)))
if len(D) != 39 or len({row[0] for row in D}) != 39:
    raise ValueError("Expected 39 distinct QLP sectors")
def measure(off):
    """detrend with mask at phase offset 'off', return depths (all, groups)"""
    T=[];F=[];W=[];S=[]
    tc=t0+off*P
    for sec,t,f in D:
        ph=((t-tc+P/2)%P)-P/2; intr=np.abs(ph)<0.75*T14
        _,tr=flatten(t[~intr],f[~intr],method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
        r=f/np.interp(t,t[~intr],tr)-1; ok=np.isfinite(r)
        mad=1.4826*np.nanmedian(np.abs(r[ok&~intr])); ok&=np.abs(r)<5*mad
        T.append(t[ok]);F.append(r[ok]);W.append(np.full(ok.sum(),1/mad**2));S.append(np.full(ok.sum(),sec))
    t=np.concatenate(T);f=np.concatenate(F);w=np.concatenate(W);s=np.concatenate(S)
    inn=np.abs(((t-tc+P/2)%P)-P/2)<0.4*T14
    res={}
    for lab,mk in (('all',np.ones_like(inn)),('S1-39',s<=39),('S56-69',(s>=56)&(s<=69)),('S87-98',s>=87)):
        mm=inn&mk; res[lab]=(float(-np.sum(f[mm]*w[mm])/np.sum(w[mm])),float(1/np.sqrt(np.sum(w[mm]))))
    ep=np.round((t-tc)/P).astype(int)
    for lab,mk in (('odd',ep%2==1),('even',ep%2==0)):
        mm=inn&mk; res[lab]=(float(-np.sum(f[mm]*w[mm])/np.sum(w[mm])),float(1/np.sqrt(np.sum(w[mm]))))
    return off,res
offs=np.linspace(0.06,0.94,300); offs=offs[np.abs(offs-0.5)>0.05]
with Pool(nproc) as p: R=dict(p.map(measure,[0.0]+list(offs)))
obs=R[0.0]; json.dump({str(k):v for k,v in R.items()},open(f'{out}/qlp375_null{tag}.json','w'))
print(f'QLP sectors: {[d[0] for d in D]} ({len(D)}); ephemeris P={P} T0={t0}')
for lab in ('all','S1-39','S56-69','S87-98'):
    d,e=obs[lab]; nul=np.array([R[o][lab][0] for o in offs])
    print(f'{lab}: depth {d*1e6:.0f} +- {e*1e6:.0f} ppm (white {d/e:.1f}σ); re-detrended null n={len(nul)} mean {nul.mean()*1e6:.0f} std {nul.std()*1e6:.0f} max {nul.max()*1e6:.0f} ppm -> {d/nul.std():.1f}σ_emp (no mean subtraction), {(d-nul.mean())/nul.std():.1f}σ_emp (mean-subtracted), p=(k+1)/(n+1)={(np.sum(nul>=d)+1)/(len(nul)+1):.4f}; depth +- emp err: {d*1e6:.0f} +- {nul.std()*1e6:.0f}')
for lab in ('odd','even'): print(lab, f'{obs[lab][0]*1e6:.0f} +- {obs[lab][1]*1e6:.0f} (white)')
# The odd minus even depth at every shifted phase calibrates the observed contrast.
d=lambda r: (r['odd'][0]-r['even'][0])*1e6
o=d(obs); nul=np.array([d(R[x]) for x in offs])
print(f'odd - even: {o:.0f} +- {np.hypot(obs["odd"][1],obs["even"][1])*1e6:.0f} ppm (white); re-detrended null n={len(nul)} mean {nul.mean():.0f} std {nul.std():.0f} ppm -> {(o-nul.mean())/nul.std():.2f}σ_emp (mean-subtracted); {np.sum(abs(nul-nul.mean())>=abs(o-nul.mean()))} of {len(nul)} as far from the mean')
