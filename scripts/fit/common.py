"""Shared helpers for the TIC 375035131 transit analysis."""
import warnings; warnings.filterwarnings("ignore")
import os, glob, json
from pathlib import Path
import numpy as np
from astropy.io import fits
from wotan import flatten

ROOT = Path(__file__).resolve().parents[2]
DATA = os.environ.get('TIC_RAW', str(ROOT / 'local/discovery_2026-12-09/data'))
OUT = os.environ.get('TIC_FIT_OUT', str(ROOT / 'data/fit'))
FIG = os.environ.get('TIC_FIG', str(ROOT / 'paper/figures'))
TIC = 375035131

# Historical "search" mask seed from the preliminary all-sector two-minute
# refinement, including S87-98. The original FFI BLS values are in the funnel CSV.
P_SEARCH, T0_SEARCH, EP_SEARCH, ET0_SEARCH = 3.962064, 2291.5220, 3.8e-5, 0.003
T14_H = 2.27                       # earlier trapezoid T14 [h]; used for mask/box widths only
T14 = T14_H / 24.
BOXHW = 0.4 * T14                  # half-width of the in-transit box for depth measurements [d]


def phase_dt(t, P, T0, off=0.0):
    """time from the nearest (offset) conjunction [d], in (-P/2, P/2]"""
    return ((t - T0 - off * P + P / 2) % P) - P / 2


def epoch(t, P, T0):
    return np.round((t - T0) / P)


def load_2min():
    """SPOC 2-min PDCSAP, QUALITY==0, normalised per sector. Returns dict sector -> (t, f, ferr)."""
    out = {}
    for fn in sorted(glob.glob(f'{DATA}/spoc2min/*{TIC:016d}*lc.fits')):
        with fits.open(fn) as h:
            x = h[1].data
            sec = int(h[0].header['SECTOR'])
            if sec in out:
                raise ValueError(f'Duplicate two-minute light curve for Sector {sec}: {fn}')
            if int(h[0].header['TICID']) != TIC:
                raise ValueError(f'Unexpected target in {fn}')
            m = (x['QUALITY'] == 0) & np.isfinite(x['PDCSAP_FLUX']) & np.isfinite(x['TIME'])
            t = np.asarray(x['TIME'][m], float); f = np.asarray(x['PDCSAP_FLUX'][m], float)
            e = np.asarray(x['PDCSAP_FLUX_ERR'][m], float)
        med = np.nanmedian(f)
        out[sec] = (t, f / med, e / med)
    return out


def load_ffi():
    z = np.load(f'{DATA}/lc_ffi/{TIC}.npz')
    t = z['t'].astype(float); f = z['f'].astype(float); s = z['s'].astype(int)
    out = {}
    for sec in np.unique(s):
        m = (s == sec) & np.isfinite(f) & np.isfinite(t)
        ff = f[m] / np.nanmedian(f[m])
        out[int(sec)] = (t[m], ff, np.full(m.sum(), np.nan))
    return out


def make_mask(t, eph, offsets, hw_extra=0.0):
    """True where a point lies inside a masked window. eph=(P,T0,eP,eT0,cov) ; half-width per epoch
    = 0.75*T14 + 3*sigma_pred(epoch) + hw_extra."""
    P, T0, eP, eT0, cov = eph
    m = np.zeros(len(t), bool)
    for off in offsets:
        n = np.round((t - T0 - off * P) / P)
        sig = np.sqrt(eT0 ** 2 + (n * eP) ** 2 + 2 * n * cov)
        hw = 0.75 * T14 + 3 * sig + hw_extra
        m |= np.abs(phase_dt(t, P, T0, off)) < hw
    return m


def prewhiten_model(t, r, maxit=5, thr=0.03, nharm=3):
    """Iterative Lomb-Scargle prewhitening (as in search.py `prewhiten`, but returns the summed
    harmonic model without the constant term). r: zero-mean flux."""
    from astropy.timeseries import LombScargle
    model = np.zeros_like(r); comps = []
    res = r.copy()
    for it in range(maxit):
        ls = LombScargle(t, res)
        fr, pw = ls.autopower(minimum_frequency=0.5, maximum_frequency=20, samples_per_peak=5)
        i = np.argmax(pw)
        if pw[i] < thr: break
        f0 = fr[i]; comps.append(f0)
        X = [np.ones_like(t)]
        for h in range(1, nharm + 1): X += [np.sin(2 * np.pi * h * f0 * t), np.cos(2 * np.pi * h * f0 * t)]
        X = np.array(X).T; c, *_ = np.linalg.lstsq(X, res, rcond=None)
        m = X[:, 1:] @ c[1:]
        res = res - m; model += m
    return model, comps


def harm_eval(t_fit, r_fit, t_all, freqs, nharm=3):
    """Joint least-squares of all harmonic components on fitting points, evaluated on t_all."""
    def design(t):
        X = [np.ones_like(t)]
        for f0 in freqs:
            for h in range(1, nharm + 1): X += [np.sin(2 * np.pi * h * f0 * t), np.cos(2 * np.pi * h * f0 * t)]
        return np.array(X).T
    if not freqs: return np.zeros_like(t_all)
    c, *_ = np.linalg.lstsq(design(t_fit), r_fit, rcond=None)
    return design(t_all)[:, 1:] @ c[1:]


def detrend_sector(t, f, mask, method, gp_params=None, niter=2, clip=5.0):
    """Detrend one sector with points in `mask` excluded from the trend fit (trend interpolated/predicted
    there). Symmetric `clip`-sigma rejection on residuals (iterated, rejected points also excluded from
    the trend). Returns residual r=f/trend-1, keep flag, sigma (robust std of out-of-mask residuals), info."""
    good = np.ones(len(t), bool); info = {}
    for it in range(niter + 1):
        use = good & ~mask
        if method == 'bw05':
            _, tr = flatten(t[use], f[use], method='biweight', window_length=0.5, break_tolerance=0.4,
                            return_trend=True)
            ok = np.isfinite(tr)
            trend = np.interp(t, t[use][ok], tr[ok])
        elif method in ('pw_bw03', 'pw_bw05'):   # pw_bw05 added after the interim review (window test)
            if it == 0 or 'freqs' not in info:
                _, freqs = prewhiten_model(t[use], f[use] - np.median(f[use]))
                info['freqs'] = freqs
            harm = harm_eval(t[use], f[use] - np.median(f[use]), t, info['freqs'])
            g = f - harm
            _, tr = flatten(t[use], g[use], method='biweight', window_length=0.3 if method == 'pw_bw03' else 0.5, break_tolerance=0.4,
                            return_trend=True)
            ok = np.isfinite(tr)
            trend = harm + np.interp(t, t[use][ok], tr[ok])
        elif method == 'gp':
            trend, gp_params = gp_trend(t, f, use, gp_params)
            info['gp'] = gp_params
        else:
            raise ValueError(method)
        r = f / trend - 1
        sig = 1.4826 * np.median(np.abs(r[use] - np.median(r[use])))
        newgood = np.abs(r) < clip * sig
        if it < niter and np.array_equal(newgood, good): good = newgood; break
        good = newgood
    good &= np.isfinite(r)
    sig = 1.4826 * np.median(np.abs(r[good & ~mask] - np.median(r[good & ~mask])))
    return r, good, sig, info


def gp_trend(t, f, use, params=None):
    """celerite2 RotationTerm + SHO(Q=1/sqrt2) GP fitted (if params is None) to 10-min binned
    out-of-mask data, then conditioned on all usable 2-min points and predicted everywhere."""
    import celerite2
    from celerite2 import terms
    from scipy.optimize import minimize
    tu, fu = t[use], f[use]
    mu = np.median(fu)

    def build(p):
        lsig, lper, lq0, ldq, frac, lsig2, lrho2, ljit = p
        k = terms.RotationTerm(sigma=np.exp(lsig), period=np.exp(lper), Q0=np.exp(lq0), dQ=np.exp(ldq),
                               f=frac)
        k += terms.SHOTerm(sigma=np.exp(lsig2), rho=np.exp(lrho2), Q=1 / np.sqrt(2))
        return k, np.exp(ljit)
    if params is None:
        b = np.floor((tu - tu[0]) / (10 / 1440)).astype(int)
        u, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
        tb = np.bincount(inv, tu) / cnt; fb = np.bincount(inv, fu) / cnt - mu
        wn = 1.4826 * np.median(np.abs(np.diff(fb))) / np.sqrt(2)
        p0 = np.array([np.log(np.std(fb) + 1e-6), np.log(0.928), np.log(1.0), np.log(1.0), 0.5,
                       np.log(0.3 * np.std(fb) + 1e-6), np.log(1.0), np.log(wn)])
        bounds = [(-12, 0), (np.log(0.85), np.log(1.0)), (np.log(0.1), np.log(100)), (np.log(1e-2), np.log(100)),
                  (0.01, 1.0), (-14, 0), (np.log(0.3), np.log(10)), (-12, -2)]

        def nll(p):
            try:
                k, jit = build(p)
                gp = celerite2.GaussianProcess(k, mean=0.0); gp.compute(tb, yerr=jit)
                v = -gp.log_likelihood(fb)
                return v if np.isfinite(v) else 1e25
            except Exception:
                return 1e25
        best = minimize(nll, p0, method='L-BFGS-B', bounds=bounds)
        params = best.x
    k, jit = build(params)
    # white noise for the 2-min conditioning: robust point-to-point scatter
    wn2 = 1.4826 * np.median(np.abs(np.diff(fu))) / np.sqrt(2)
    gp = celerite2.GaussianProcess(k, mean=0.0); gp.compute(tu, yerr=wn2)
    pred = gp.predict(fu - mu, t=t, return_cov=False, return_var=False) + mu
    return pred, params


def beta_factor(t, r, sig, sec, bins_min=(60, 75, 90, 105, 120)):
    """Time-averaging beta (Pont+06, Winn+08) of normalised residuals; bins are contiguous time bins within
    each sector (no bin spans a gap > 30 min). Returns (beta_mean, dict bin->ratio)."""
    ratios = {}
    for bm in bins_min:
        num = []
        for s in np.unique(sec):
            m = sec == s; tt = t[m]; rr = r[m] / sig[m]
            cad = np.median(np.diff(tt)) * 1440
            seg = np.concatenate([[0], np.cumsum(np.diff(tt) > max(30, 1.5 * cad) / 1440)])
            b = np.floor((tt - tt[0]) / (bm / 1440)).astype(int) + 100000 * seg
            u, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
            mean = np.bincount(inv, rr) / cnt
            nexp = bm / cad
            if nexp < 2: continue
            ok = cnt >= 0.8 * nexp
            num.append((mean[ok], cnt[ok], np.full(ok.sum(), cad)))
        if not num: continue
        # normalise each bin mean by its white expectation 1/sqrt(N) (mixed cadences allowed)
        z = np.concatenate([a * np.sqrt(c) for a, c, _ in num])
        M = len(z)
        sN = np.std(z) / np.sqrt(M / (M - 1))
        sNr = 1.4826 * np.median(np.abs(z - np.median(z))) / np.sqrt(M / (M - 1))
        ratios[bm] = (sN, sNr)
    beta = float(np.mean([v[0] for v in ratios.values()]))
    return beta, ratios


def box_depth(t, f, w, P, T0, off=0.0, sel=None, hw=BOXHW):
    m = np.abs(phase_dt(t, P, T0, off)) < hw
    if sel is not None: m &= sel
    if m.sum() == 0: return np.nan, np.nan, 0
    sw = np.sum(w[m]); return -np.sum(f[m] * w[m]) / sw, 1 / np.sqrt(sw), int(m.sum())


def save_json(obj, fn):
    with open(fn, 'w') as fo: json.dump(obj, fo, indent=1, default=float)
