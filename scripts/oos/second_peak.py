"""Retrospective S87-98 test of the second and third BLS peaks of TIC 375035131.

The Sectors 1-69 FFI search returned further peaks after masking the 3.96-d signal
(data/search/tic375035131_peaks.json). This script measures each one at its original BLS
period, epoch and duration in the nine later SPOC two-minute sectors. The detrending is that
of oos_random_ephem.py and masks no transit. Cadences within 0.07 d of the 3.96-d transits
predicted by the all-sector fit (Table 4) are dropped after detrending.
The main-signal depth is also repeated without the 1.261-d windows (+-0.04 d).

Controls: 20,000 random ephemerides on the same residuals, uniform phase, trial periods within
about -17/+27% of the tested one, excluding 1% around it, low-order ratios of the 3.96-d period
and multiples of 0.464 d (half the rotation period).

usage: second_peak.py <dir with SPOC FITS> <output.json>
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from wotan import flatten

DDIR, OUT = Path(sys.argv[1]), Path(sys.argv[2])
PEAKS = json.loads((Path(__file__).resolve().parents[2] / 'data/search/tic375035131_peaks.json').read_text())['peaks']
SECTORS = [87, 89, 90, 93, 94, 95, 96, 97, 98]
PMAIN, TMAIN = 3.9620626, 2560.94480      # Table 4 of the paper
PROT = 0.928


def prewhiten(t, r, maxit=5, thr=0.03):
    for _ in range(maxit):
        fr, pw = LombScargle(t, r).autopower(minimum_frequency=0.5, maximum_frequency=20, samples_per_peak=5)
        i = np.argmax(pw)
        if pw[i] < thr: break
        ph = 2 * np.pi * fr[i] * t
        X = np.column_stack([np.ones_like(t)] + [g(h * ph) for h in (1, 2, 3) for g in (np.sin, np.cos)])
        c = np.linalg.lstsq(X, r, rcond=None)[0]
        r = r - X @ c + c[0]
    return r


def load(method):
    T, F, W, S = [], [], [], []
    for fn in sorted(DDIR.glob('*0000000375035131*lc.fits')):
        with fits.open(fn) as h:
            sec = h[0].header['SECTOR']
            if sec not in SECTORS: continue
            if int(h[0].header["TICID"]) != 375035131:
                raise ValueError(f"Unexpected target in {fn}")
            x = h[1].data
            m = (x['QUALITY'] == 0) & np.isfinite(x['PDCSAP_FLUX']) & np.isfinite(x['TIME'])
            t, f = np.array(x['TIME'][m], float), np.array(x['PDCSAP_FLUX'][m], float)
        f /= np.median(f)
        if method.startswith('pw'): f = prewhiten(t, f - 1) + 1
        r = flatten(t, f, method='biweight', window_length=0.3 if method.endswith('03') else 0.5, break_tolerance=0.4) - 1
        ok = np.isfinite(r)
        mad = 1.4826 * np.median(np.abs(r[ok]))
        ok &= np.abs(r) < 5 * mad
        T.append(t[ok]); F.append(r[ok]); W.append(np.full(ok.sum(), mad ** -2)); S.append(sec)
    if sorted(S) != SECTORS:
        raise ValueError(f'Expected exactly one file per sector in {SECTORS}, got {sorted(S)}')
    return tuple(map(np.concatenate, (T, F, W)))


def drop(lc, P, T0, hw):
    keep = np.abs((lc[0] - T0 + P / 2) % P - P / 2) > hw
    return tuple(a[keep] for a in lc)


def box(t, wf, w, p, t0, hw):
    m = np.abs((t - t0 + p / 2) % p - p / 2) < hw
    return -wf[m].sum() / w[m].sum() * 1e6, 1e6 / np.sqrt(w[m].sum()), len(np.unique(np.round((t[m] - t0) / p)))


def test(t, f, w, P, T0, dur_h, n=20000, seed=42):
    wf, hw = w * f, 0.4 * dur_h / 24
    depth = lambda p, t0: box(t, wf, w, p, t0, hw)

    d, e, ntr = depth(P, T0)
    bad = [P] + [PMAIN * a / b for a in range(1, 5) for b in range(1, 6)] + [PROT * k / 2 for k in range(1, 50)]
    rng, nul = np.random.default_rng(seed), []
    while len(nul) < n:
        p = rng.uniform(P / 1.2, P * 1.27)
        if any(abs(p / b - 1) < 0.01 for b in bad): continue
        nul.append(depth(p, rng.uniform(t.min(), t.min() + p))[:2])
    nul = np.array(nul)
    k, ks = int((nul[:, 0] >= d).sum()), int((nul[:, 0] / nul[:, 1] >= d / e).sum())
    return dict(P_days=P, T0_btjd=T0, duration_h=dur_h, depth_ppm=d, white_err_ppm=e, n_events=ntr, n_controls=n, seed=seed,
                null_mean_ppm=nul[:, 0].mean(), null_std_ppm=nul[:, 0].std(), null_max_ppm=nul[:, 0].max(),
                sigma_emp=(d - nul[:, 0].mean()) / nul[:, 0].std(), n_depth_ge=k, n_snr_ge=ks, p_depth=(k + 1) / (n + 1), p_snr=(ks + 1) / (n + 1))


res = {}
for method in ('pw_bw03', 'pw_bw05', 'bw05'):
    full = load(method)
    main, second = PEAKS[:2]
    for name, (t, f, w) in (('all', full), ('without_1.261d_windows', drop(full, second['P'], second['t0'], 0.04))):
        d, e, n = box(t, w * f, w, main['P'], main['t0'], 0.4 * main['dur_h'] / 24)
        res[f'{method}_main_{name}'] = dict(P_days=main['P'], T0_btjd=main['t0'], duration_h=main['dur_h'], depth_ppm=d, white_err_ppm=e, n_events=n)
        print(method, 'main', name, round(d), round(e), n)
    lc = drop(full, PMAIN, TMAIN, 0.07)
    for pk in PEAKS[1:]:
        key = f"{method}_P{pk['P']:.3f}"
        res[key] = test(*lc, pk['P'], pk['t0'], pk['dur_h'])
        print(key, {k: round(v, 5) for k, v in res[key].items()}, flush=True)
OUT.write_text(json.dumps(dict(sectors=SECTORS, results=res), indent=1) + '\n')
