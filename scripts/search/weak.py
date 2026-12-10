"""Re-check of a weak candidate in one photometric data set with an empirical (red-noise) null.
Usage: python weak.py TIC P T0 T14_h DATASET OUTDIR [NMASKNULL]
  DATASET: spoc2min (local data/spoc2min/*<tic>*.fits, PDCSAP), qlp (KSPSAP from S3, cached in OUTDIR/qlp_<tic>/),
           ffi (data/lc_ffi/<tic>.npz, TESS-SPOC FFI PDCSAP, 10-min bins; what the search used)
Method (same for every data set):
  per sector: flux/median; biweight (wotan) window 0.5 d, break_tolerance 0.4 d; 5-MAD symmetric clip; weight 1/MAD^2.
  depth = weighted mean of -flux within |phase| < 0.4 T14 of the transit centre.
  Two detrending variants:
   U (unmasked): one detrending; null = same estimator at 600 phase offsets in [0.06,0.94] (|off-0.5|>0.05).
   M (transit-masked, |phase|<0.75 T14 excluded from the trend fit, trend interpolated): the signal is measured with the
     mask at the true phase; the null re-detrends with the mask moved to each null phase (NMASKNULL offsets), so signal
     and null are treated identically. (Using the true-phase-masked light curve for the null would bias significance up.)
  sigma_emp = depth / std(null); p_emp = (#null >= depth + 1)/(n_null + 1).
"""
import warnings; warnings.filterwarnings("ignore")
import sys, os, re, io, glob, json, numpy as np, urllib.request
from astropy.io import fits
from wotan import flatten
from concurrent.futures import ThreadPoolExecutor
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

tic, P, t0, T14h, ds, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
NM = int(sys.argv[7]) if len(sys.argv) > 7 else 150
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
os.makedirs(out, exist_ok=True); T14 = T14h/24
tt = f"{tic:016d}"
YEARS = [(1, 13), (14, 26), (27, 39), (40, 55), (56, 69), (70, 83), (84, 96), (97, 140)]

def load():
    segs = []
    if ds == 'spoc2min':
        for fn in sorted(glob.glob(f'{A}/data/spoc2min/*{tt}*lc.fits')):
            h = fits.open(fn); x = h[1].data; sec = h[0].header['SECTOR']
            m = (x['QUALITY'] == 0) & np.isfinite(x['TIME']) & np.isfinite(x['PDCSAP_FLUX'])
            segs.append((sec, x['TIME'][m].astype(float), x['PDCSAP_FLUX'][m].astype(float)))
    elif ds == 'ffi':
        z = np.load(f'{A}/data/lc_ffi/{tic}.npz')
        for sec in np.unique(z['s']):
            m = z['s'] == sec; segs.append((int(sec), z['t'][m].astype(float), z['f'][m].astype(float)))
    elif ds == 'qlp':
        cd = f'{out}/qlp_{tic}'; os.makedirs(cd, exist_ok=True)
        def get(sec):
            fn = f'{cd}/qlp_s{sec:04d}.fits'
            try:
                if not os.path.exists(fn):
                    pre = f"mast/hlsp/qlp/s{sec:04d}/{tt[0:4]}/{tt[4:8]}/{tt[8:12]}/{tt[12:16]}/"
                    xml = urllib.request.urlopen(f"https://stpubdata.s3.amazonaws.com/?prefix={pre}&list-type=2", timeout=60).read().decode()
                    ks = re.findall(r'<Key>([^<]*llc\.fits)</Key>', xml)
                    if not ks: return None
                    open(fn, 'wb').write(urllib.request.urlopen("https://stpubdata.s3.amazonaws.com/"+ks[0], timeout=120).read())
                h = fits.open(fn); x = h[1].data
                col = 'KSPSAP_FLUX' if 'KSPSAP_FLUX' in x.columns.names else 'DET_FLUX'   # QLP renamed the column from S56 on
                m = np.isfinite(x['TIME']) & np.isfinite(x[col]) & (x['QUALITY'] == 0)
                return (sec, x['TIME'][m].astype(float), x[col][m].astype(float))
            except Exception as e:
                print('QLP sector', sec, 'error', e); return None
        with ThreadPoolExecutor(6) as ex: segs = [r for r in ex.map(get, range(1, 116)) if r]
    segs = [(s, t, f/np.nanmedian(f)) for s, t, f in segs if len(t) > 100]
    return sorted(segs)

segs = load()
print(ds, 'sectors:', [s for s, _, _ in segs], 'n =', len(segs), flush=True)
cad = {s: float(np.median(np.diff(t))*1440) for s, t, _ in segs}

def detrend(off=None):
    T, F, W, S = [], [], [], []
    for sec, t, f in segs:
        if off is None:
            r = flatten(t, f, method='biweight', window_length=0.5, break_tolerance=0.4)-1; msk = np.zeros(len(t), bool)
        else:
            msk = np.abs(((t-t0-off*P+P/2) % P)-P/2) < 0.75*T14
            _, tr = flatten(t[~msk], f[~msk], method='biweight', window_length=0.5, break_tolerance=0.4, return_trend=True)
            r = f/np.interp(t, t[~msk], tr)-1
        ok = np.isfinite(r)
        mad = 1.4826*np.nanmedian(np.abs(r[ok & ~msk]-np.nanmedian(r[ok & ~msk]))); ok &= np.abs(r) < 5*mad
        T.append(t[ok]); F.append(r[ok]); W.append(np.full(ok.sum(), 1/mad**2)); S.append(np.full(ok.sum(), sec))
    return np.concatenate(T), np.concatenate(F), np.concatenate(W), np.concatenate(S)

def dep(t, f, w, off=0., mask=None):
    m = np.abs(((t-t0-off*P+P/2) % P)-P/2) < 0.4*T14
    if mask is not None: m &= mask
    if m.sum() == 0: return np.nan, np.nan, 0
    return -np.sum(f[m]*w[m])/np.sum(w[m]), 1/np.sqrt(np.sum(w[m])), int(m.sum())

res = dict(tic=tic, P=P, t0=t0, T14_h=T14h, dataset=ds, sectors=[int(s) for s, _, _ in segs], cadence_min=cad)
offs = np.linspace(0.06, 0.94, 600); offs = offs[np.abs(offs-0.5) > 0.05]
# U: unmasked
tU, fU, wU, sU = detrend(None)
d, e, n = dep(tU, fU, wU); nul = np.array([dep(tU, fU, wU, o)[0] for o in offs])
res['U'] = dict(depth=d*1e6, err_white=e*1e6, n_in=n, null_n=len(nul), null_mean=nul.mean()*1e6, null_std=nul.std()*1e6,
                sigma_emp=d/nul.std(), p_emp=(np.sum(nul >= d)+1)/(len(nul)+1), null_max=nul.max()*1e6, ratio_null_to_white=nul.std()/e)
print('U', json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in res['U'].items()}), flush=True)
# M: masked, consistent null
tM, fM, wM, sM = detrend(0.)
d, e, n = dep(tM, fM, wM)
offsM = np.linspace(0.06, 0.94, NM); offsM = offsM[np.abs(offsM-0.5) > 0.05]
nulM = []; nul87 = []
for o in offsM:
    a, b, c, s4 = detrend(o); nulM.append(dep(a, b, c, o)[0])
    if (s4 >= 87).any(): nul87.append(dep(a, b, c, o, s4 >= 87)[0])
nulM = np.array(nulM); nul87 = np.array(nul87)
res['M'] = dict(depth=d*1e6, err_white=e*1e6, n_in=n, null_n=len(nulM), null_mean=nulM.mean()*1e6, null_std=nulM.std()*1e6,
                sigma_emp=d/nulM.std(), p_emp=(np.sum(nulM >= d)+1)/(len(nulM)+1), null_max=nulM.max()*1e6, ratio_null_to_white=nulM.std()/e)
print('M', json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in res['M'].items()}), flush=True)
scale = nulM.std()/e   # red-noise inflation factor applied to sub-sample errors below
res['red_noise_scale_M'] = scale
# consistency tests on the masked light curve (errors inflated by the empirical scale)
ep = np.round((tM-t0)/P).astype(int)
sub = {}
for lab, mk in (('odd', ep % 2 == 1), ('even', ep % 2 == 0)):
    a, b, c = dep(tM, fM, wM, 0, mk); sub[lab] = (a*1e6, b*scale*1e6, c)
sub['odd_even_diff_sigma'] = abs(sub['odd'][0]-sub['even'][0])/np.hypot(sub['odd'][1], sub['even'][1])
a, b, c = dep(tU, fU, wU, 0.5); sub['secondary_phase0.5_U'] = (a*1e6, b*res['U']['ratio_null_to_white']*1e6, c)
for lo, hi in YEARS:
    mk = (sM >= lo) & (sM <= hi)
    if mk.sum() == 0: continue
    a, b, c = dep(tM, fM, wM, 0, mk)
    if c == 0: continue
    sub[f'S{lo}-{hi}'] = (a*1e6, b*scale*1e6, c, int(len(np.unique(ep[mk & (np.abs(((tM-t0+P/2) % P)-P/2) < 0.4*T14)]))))
# chi2 of per-year depths vs. the mean
yy = [v for k, v in sub.items() if k.startswith('S') and isinstance(v, tuple)]
if len(yy) > 1:
    y = np.array([v[0] for v in yy]); s_ = np.array([v[1] for v in yy]); mu = np.sum(y/s_**2)/np.sum(1/s_**2)
    sub['years_chi2'] = float(np.sum(((y-mu)/s_)**2)); sub['years_dof'] = len(y)-1
for lab, mk in (('S<=86 (search-epoch sectors)', sM <= 86), ('S>=87 (after the search data)', sM >= 87)):
    if mk.sum():
        a, b, c = dep(tM, fM, wM, 0, mk)
        if c: sub[lab] = (a*1e6, b*scale*1e6, c)
res['sub'] = sub
for k, v in sub.items(): print(k, v)
# out-of-sample-like null for S>=87 subset, masked & consistent
if (sM >= 87).any():
    d87 = dep(tM, fM, wM, 0, sM >= 87)[0]; nl = nul87
    res['S87plus_M'] = dict(depth=d87*1e6, null_std=nl.std()*1e6, sigma_emp=d87/nl.std(), p_emp=(np.sum(nl >= d87)+1)/(len(nl)+1), null_n=len(nl))
    print('S87+ masked:', res['S87plus_M'])
# ephemeris drift
res['note'] = 'errors of sub-samples = white error x red_noise_scale_M (or U-scale for secondary)'
json.dump(res, open(f'{out}/weak_{tic}_{ds}.json', 'w'), indent=1, default=float)
# plot fold (masked LC)
ph = (((tM-t0+P/2) % P)-P/2)*24; m = np.abs(ph) < 4*T14h
bins = np.linspace(-4*T14h, 4*T14h, 41); idx = np.digitize(ph[m], bins)
bx = [np.mean(ph[m][idx == k]) for k in range(1, len(bins)) if np.sum(idx == k) > 5]
by = [np.average(fM[m][idx == k], weights=wM[m][idx == k])*1e6 for k in range(1, len(bins)) if np.sum(idx == k) > 5]
be = [scale/np.sqrt(np.sum(wM[m][idx == k]))*1e6 for k in range(1, len(bins)) if np.sum(idx == k) > 5]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].errorbar(bx, by, be, fmt='o', ms=3); ax[0].axhline(0, color='k', lw=.5); ax[0].axhline(-res['M']['depth'], color='C3', ls=':')
ax[0].axvspan(-T14h/2, T14h/2, color='0.9'); ax[0].set_xlabel('hours from mid-transit'); ax[0].set_ylabel('rel. flux [ppm]')
ax[0].set_title(f'TIC {tic} {ds}: {res["M"]["depth"]:.0f} ppm, {res["M"]["sigma_emp"]:.1f} sigma_emp', fontsize=9)
ax[1].hist(nulM*1e6, 30, color='0.6', label='null (masked, re-detrended)'); ax[1].axvline(res['M']['depth'], color='C3', label='at ephemeris')
ax[1].set_xlabel('depth [ppm]'); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(f'{out}/weak_{tic}_{ds}.png', dpi=150); plt.close()
