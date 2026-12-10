"""QLP (KSPSAP) independent detection of the TIC 375035131 signal, with an empirical red-noise null.
Usage: python qlp375.py OUTDIR"""
import warnings; warnings.filterwarnings("ignore")
import sys, re, io, os, numpy as np, urllib.request
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
from wotan import flatten
tic=375035131; P=3.962060; t0=2291.52385; T14=2.27/24
out=sys.argv[1]; os.makedirs(out,exist_ok=True)
tt=f"{tic:016d}"
def lst(sec):
    pre=f"mast/hlsp/qlp/s{sec:04d}/{tt[0:4]}/{tt[4:8]}/{tt[8:12]}/{tt[12:16]}/"
    x=urllib.request.urlopen(f"https://stpubdata.s3.amazonaws.com/?prefix={pre}&list-type=2",timeout=60).read().decode()
    return re.findall(r'<Key>([^<]*llc\.fits)</Key>',x)
def get(sec):
    fn=f"{out}/qlp_s{sec:04d}.fits"
    try:
        if not os.path.exists(fn):
            ks=lst(sec)
            if not ks: return None
            open(fn,'wb').write(urllib.request.urlopen("https://stpubdata.s3.amazonaws.com/"+ks[0],timeout=90).read())
        h=fits.open(fn); x=h[1].data
        col='KSPSAP_FLUX' if 'KSPSAP_FLUX' in x.columns.names else 'DET_FLUX'   # QLP renamed the column from S56 on
        m=np.isfinite(x['TIME'])&np.isfinite(x[col])&(x['QUALITY']==0)
        return sec,x['TIME'][m],x[col][m],col
    except Exception as e: return None
with ThreadPoolExecutor(8) as ex: R=[r for r in ex.map(get,range(1,100)) if r]
print('QLP sectors:',[(r[0],r[3]) for r in R], len(R))
T=[];F=[];W=[];S=[]
for sec,t,f,_ in R:
    f=f/np.nanmedian(f); ph=((t-t0+P/2)%P)-P/2; intr=np.abs(ph)<0.75*T14
    _,tr=flatten(t[~intr],f[~intr],method='biweight',window_length=0.5,break_tolerance=0.4,return_trend=True)
    r=f/np.interp(t,t[~intr],tr)-1; ok=np.isfinite(r)
    mad=1.4826*np.nanmedian(np.abs(r[ok&~intr])); ok&=np.abs(r)<5*mad
    T.append(t[ok]);F.append(r[ok]);W.append(np.full(ok.sum(),1/mad**2));S.append(np.full(ok.sum(),sec))
t=np.concatenate(T);f=np.concatenate(F);w=np.concatenate(W);s=np.concatenate(S)
def dep(off=0.,mask=None):
    m=np.abs(((t-t0-off*P+P/2)%P)-P/2)<0.4*T14
    if mask is not None: m&=mask
    return -np.sum(f[m]*w[m])/np.sum(w[m]),1/np.sqrt(np.sum(w[m])),m.sum()
d,e,n=dep()
offs=np.linspace(0.06,0.94,600); offs=offs[np.abs(offs-0.5)>0.05]
nul=np.array([dep(o)[0] for o in offs])
print(f'QLP depth (in-transit mean, |phase|<0.4 T14) {d*1e6:.0f} +- {e*1e6:.0f} ppm white ({d/e:.1f} sigma), n_in={n}')
print(f'empirical null: n={len(nul)} mean {nul.mean()*1e6:.0f} std {nul.std()*1e6:.0f} ppm max {nul.max()*1e6:.0f} -> {d/nul.std():.1f} sigma_emp; frac null>=obs {np.mean(nul>=d):.4f}')
dd,ee,_=dep(0.5); print(f'phase 0.5: {dd*1e6:.0f} +- {ee*1e6:.0f} ppm')
ep=np.round((t-t0)/P).astype(int)
for lab,mk in (('odd',ep%2==1),('even',ep%2==0)):
    a,b,_=dep(0,mk); print(f'{lab}: {a*1e6:.0f} +- {b*1e6:.0f} ppm')
for lab,mk in (('S1-39',s<=39),('S56-69',(s>=56)&(s<=69)),('S87-98 (never searched)',s>=87)):
    if mk.sum()==0: continue
    a,b,_=dep(0,mk); nn=np.array([dep(o,mk)[0] for o in offs])
    print(f'{lab}: {a*1e6:.0f} +- {b*1e6:.0f} ppm white; null std {nn.std()*1e6:.0f}, max {nn.max()*1e6:.0f} -> {a/nn.std():.1f} sigma_emp, frac null>=obs {np.mean(nn>=a):.4f}')
np.savez(f'{out}/qlp375_prepared.npz',t=t,f=f,w=w,s=s)
