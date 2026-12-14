"""Rotation and flares of TIC 375035131 from SPOC 2-min PDCSAP light curves (41 sectors).
Per sector: QUALITY==0 cadences, flux normalised by the median; flares are flagged (see below) and excluded from the
periodogram; Lomb-Scargle (astropy) on 0.05-12 d; P_rot = highest peak; period uncertainty = HWHM of the peak
(conservative, single sector); semi-amplitude from a 2-harmonic Fourier fit at P_rot (A1 = first-harmonic amplitude,
also half of the peak-to-peak of the 2-harmonic model). Flares: residuals from a 2-h running median (60 cadences) of
the flux; robust sigma = 1.4826*MAD; a flare candidate = >=3 consecutive cadences >3 sigma above zero (events merged if
separated by <10 min)."""
import sys, glob, json, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
OUT = sys.argv[1]
import os
from pathlib import Path
raw = Path(os.environ.get('TIC_RAW', Path(__file__).resolve().parents[2] / 'local/discovery_2026-12-09/data'))
files = sorted(glob.glob(str(raw / 'spoc2min/*375035131*_lc.fits')))
rows, store, flares = [], {}, []
fgrid = np.linspace(1/12., 1/0.05, 60000)
for fn in files:
    sec = fits.getheader(fn, 0)['SECTOR']; d = fits.getdata(fn, 1)
    m = (d['QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME'])
    t = d['TIME'][m].astype(float); f = d['PDCSAP_FLUX'][m].astype(float); e = d['PDCSAP_FLUX_ERR'][m].astype(float)
    med = np.nanmedian(f); f = f/med; e = e/med
    # flare detection on residuals from a 2-h running median (computed per contiguous segment)
    seg = np.concatenate([[0], np.where(np.diff(t) > 0.5)[0]+1, [len(t)]])
    trend = np.empty_like(f)
    for a, b in zip(seg[:-1], seg[1:]): trend[a:b] = median_filter(f[a:b], size=61, mode='nearest')
    r = f - trend; sig = 1.4826*np.median(np.abs(r - np.median(r)))
    hi = r > 3*sig
    # runs of >=3 consecutive cadences (consecutive in cadence number)
    cad = d['CADENCENO'][m]; ev = []; i = 0
    while i < len(hi):
        if hi[i]:
            j = i
            while j+1 < len(hi) and hi[j+1] and cad[j+1]-cad[j] == 1: j += 1
            if j - i + 1 >= 3: ev.append((i, j))
            i = j+1
        else: i += 1
    merged = []
    for a, b in ev:
        if merged and (t[a]-t[merged[-1][1]])*1440 < 10: merged[-1] = (merged[-1][0], b)
        else: merged.append((a, b))
    fmask = np.zeros(len(t), bool)
    for a, b in merged:
        fmask[max(a-5, 0):min(b+30, len(t))] = True   # pad: 10 min before, 60 min after peak run
        flares.append(dict(sector=int(sec), t_peak=float(t[a+np.argmax(r[a:b+1])]), amp=float(r[a:b+1].max()),
                           n_cad=int(b-a+1), sigma=float(sig)))
    # Lomb-Scargle without flares and with 5-sigma upper clipping
    k = ~fmask
    ls = LombScargle(t[k], f[k]); p = ls.power(fgrid)
    ib = np.argmax(p); fb = fgrid[ib]; P = 1/fb
    half = p[ib]/2; lo = ib; hi_ = ib
    while lo > 0 and p[lo] > half: lo -= 1
    while hi_ < len(p)-1 and p[hi_] > half: hi_ += 1
    sP = 0.5*abs(1/fgrid[lo] - 1/fgrid[hi_])/2*2/2  # HWHM in period
    sP = abs(1/fgrid[lo]-1/fgrid[hi_])/2
    # if the highest peak is the first harmonic of the ~0.928 d signal, fit the model at 2P
    half_flag = abs(P/0.928 - 0.5) < 0.03
    Pfit = 2*P if half_flag else P
    # false-alarm check for the flare detector: same criterion on negative excursions (-r)
    lo_ = -r > 3*sig; nneg = 0; i2 = 0
    while i2 < len(lo_):
        if lo_[i2]:
            j2 = i2
            while j2+1 < len(lo_) and lo_[j2+1] and cad[j2+1]-cad[j2] == 1: j2 += 1
            if j2 - i2 + 1 >= 3: nneg += 1
            i2 = j2+1
        else: i2 += 1
    # 2-harmonic fit
    w = 2*np.pi/Pfit; X = np.vstack([np.ones(k.sum()), np.sin(w*t[k]), np.cos(w*t[k]), np.sin(2*w*t[k]), np.cos(2*w*t[k])]).T
    c, *_ = np.linalg.lstsq(X, f[k], rcond=None); A1 = np.hypot(c[1], c[2]); A2 = np.hypot(c[3], c[4])
    ph = np.linspace(0, 1, 500); mod = c[0]+c[1]*np.sin(2*np.pi*ph)+c[2]*np.cos(2*np.pi*ph)+c[3]*np.sin(4*np.pi*ph)+c[4]*np.cos(4*np.pi*ph)
    # second-highest peak not within 10% of P or its 2x/0.5x alias
    mask2 = np.ones(len(fgrid), bool)
    for fac in (0.5, 1, 2): mask2 &= np.abs(fgrid - fac*fb) > 0.1*fac*fb
    P2 = 1/fgrid[mask2][np.argmax(p[mask2])]; pw2 = p[mask2].max()
    span = t.max()-t.min(); dt_obs = k.sum()*2/1440
    rows.append(dict(sector=int(sec), t_mid=float(np.median(t)), n=int(m.sum()), span_d=round(span, 2), P_rot=P, sigP_hwhm=sP,
                     power=float(p[ib]), semi_amp_1harm=A1, semi_amp_2harm=A2, half_ptp_model=(mod.max()-mod.min())/2,
                     rms=float(np.std(f[k])), half_flag=half_flag, P_fit=Pfit, n_neg_events=nneg, P_next=P2, power_next=float(pw2), n_flares=len(merged),
                     t_obs_d=float(len(t)*2/1440), robust_sigma=float(sig)))
    store[int(sec)] = dict(t=t, f=f, fmask=fmask, freq=fgrid[::5], power=p[::5])
df = pd.DataFrame(rows); df.to_csv(f'{OUT}/rotation_per_sector.csv', index=False)
fl = pd.DataFrame(flares); fl.to_csv(f'{OUT}/flare_candidates.csv', index=False)
np.save(f'{OUT}/raw/rot_store.npy', store, allow_pickle=True)
pd.set_option('display.width', 250)
print(df.to_string(index=False, float_format=lambda v: f'{v:.5g}'))
Pw = np.where(df.half_flag, 2*df.P_rot, df.P_rot); good = np.abs(Pw/np.median(Pw) - 1) < 0.05
print(f'Sectors whose highest peak is P_rot/2: {df.sector[df.half_flag].tolist()} (P doubled for statistics below)')
print(f'\nSectors with P within 5% of median: {good.sum()}/{len(df)}')
print(f'P_rot median {np.median(Pw[good]):.5f} d; mean {Pw[good].mean():.5f}; std {Pw[good].std(ddof=1):.5f}; '
      f'weighted mean {np.average(Pw[good], weights=1/df.sigP_hwhm[good]**2):.5f}')
for lab, sel in [('2018-19 (S1-13)', df.sector <= 13), ('2020-21 (S27-39)', (df.sector >= 27) & (df.sector <= 39)),
                 ('2023 (S62-69)', (df.sector >= 62) & (df.sector <= 69)), ('2024-26 (S87-98)', df.sector >= 87)]:
    s = df[sel & good]; Ps = np.where(s.half_flag, 2*s.P_rot, s.P_rot)
    print(f'{lab}: N={len(s)} P_med={np.median(Ps):.5f} P_std={np.std(Ps, ddof=1):.5f} A1 med={s.semi_amp_1harm.median()*100:.2f}% '
          f'range {s.semi_amp_1harm.min()*100:.2f}-{s.semi_amp_1harm.max()*100:.2f}% half-ptp med={s.half_ptp_model.median()*100:.2f}%')
print(f'All: half peak-to-peak of 2-harmonic model: median {df.half_ptp_model.median()*100:.2f}%, range {df.half_ptp_model.min()*100:.2f}-{df.half_ptp_model.max()*100:.2f}%; semi-amp (1st harmonic) median {df.semi_amp_1harm.median()*100:.2f}%, range {df.semi_amp_1harm.min()*100:.2f}-{df.semi_amp_1harm.max()*100:.2f}%')
T = df.t_obs_d.sum(); N = len(fl)
print(f'False-alarm check: identical criterion applied to negative excursions finds {df.n_neg_events.sum()} events (vs {N} positive)')
print(f'\nFlare candidates: {N} in {T:.1f} d of 2-min data -> {N/T:.3f} per day ({N/T*365.25:.0f}/yr); Poisson err {np.sqrt(N)/T:.3f}/d')
print('amp quantiles (rel. flux):', fl.amp.quantile([0.1, 0.5, 0.9, 1.0]).round(4).to_dict())
for a in (0.01, 0.02, 0.05, 0.1): print(f'  rate of flares with amp > {a*100:.0f}%: {(fl.amp > a).sum()/T:.3f}/d')
