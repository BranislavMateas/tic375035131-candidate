"""Optimised alternatives to the non-grazing planet model for the SPOC two-minute data.

1. Grazing check (Section 4.3): maximises the log posterior of fitlib.lnprob (limb-darkening priors and the
   duration-to-log-density Jacobian included) from many starts in each branch, b < 1 - k and b > 1 - k, for all
   41 sectors and for Sectors 1-69.
2. Diluted equal-component eclipsing binary at 2P: likelihood only, same cadences and per-point errors. Two identical
   stars of free density eclipse each other every P. The pair supplies a free fraction of the aperture light. The
   eclipse shape comes from a direct integral over the limb-darkened disc, independent of batman. A non-grazing
   planet is fitted with the same code for comparison, with limb darkening fixed for both.

usage: alt_models.py <output.json>      (needs lc_2min_pw_bw03_ffionly.npz, signif_2min_pw_bw03_ffionly.json)
       alt_models.py --binary-checks <output.json>   (fixed timing or fixed pair light fractions only)
"""
import sys
from common import *
import fitlib
from eph_ffi import group_beta
from prep import get_eph
from scipy.optimize import minimize
from tmodel import claret_prior, u_to_q

NM = dict(maxiter=20000, maxfev=20000, xatol=1e-9, fatol=1e-4)
G_CGS = 6.674e-8


def load_subset(subset):
    z = np.load(f'{OUT}/lc_2min_pw_bw03_ffionly.npz')
    t, r, e, s = z['t'], z['f'], z['err'], z['sector']
    beta, _ = group_beta(f'{OUT}/signif_2min_pw_bw03_ffionly.json', s)
    P0, T00 = get_eph('ffionly')[:2]
    win = np.abs(phase_dt(t, P0, T00)) < 0.35
    if subset == 'S1-69': win &= s <= 69
    t, r, sig, w = t[win], r[win], (e * beta)[win], 1 / e[win] ** 2
    n = epoch(t, P0, T00)
    return t, r, sig, P0, T00 + int(np.round(np.sum(w * n) / np.sum(w))) * P0


def grazing(subset, nstart=12):
    t, r, sig, P0, T0ref = load_subset(subset)
    u1, u2, _ = claret_prior(); q1, q2 = u_to_q(u1, u2)
    tmp = f'{OUT}/alt_models_tmp.npz'
    rng = np.random.default_rng(1); out = {}
    for branch in ('nongrazing', 'grazing'):
        np.savez(tmp, t=t, r=r, sig=sig, expo=np.full(len(t), 2.0), Pref=P0, T0ref=T0ref, ldprior=True,
                 fixed_json='{}', gauss_json='{}', nongrazing=branch == 'nongrazing')
        fitlib.init_worker(tmp); fitlib.G['free'] = fitlib.NAMES_T14
        ok = lambda x: branch == 'nongrazing' or x[3] > 1 - x[2]
        f = lambda x: fitlib.negll(x) if ok(x) else 1e30
        best = None
        for _ in range(nstart):
            while True:
                if branch == 'grazing':
                    k = rng.uniform(0.05, 0.28); b = rng.uniform(1 - 0.5 * k, 1 + 0.8 * k); T14 = rng.uniform(2.4, 3.6) / 24
                else:
                    k = rng.uniform(0.028, 0.04); b = rng.uniform(0, 0.85); T14 = rng.uniform(2.1, 2.7) / 24
                x = np.array([P0 + rng.normal(0, 1e-5), T0ref + rng.normal(0, 2e-3), k, b, T14, q1, q2, 1e-4, 2e-5])
                if f(x) < 1e29: break
            for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
                res = minimize(f, x, method=meth, options=NM if meth != 'Powell' else dict(maxiter=20000, maxfev=20000))
                if res.fun <= f(x): x = res.x
            if best is None or f(x) < best[0]: best = (float(f(x)), x)
        out[branch] = dict(lnpost=-best[0], **dict(zip(fitlib.NAMES_T14, map(float, best[1]))))
        print(subset, branch, out[branch], flush=True)
    os.remove(tmp)
    out['delta_lnp_nongrazing_minus_grazing'] = out['nongrazing']['lnpost'] - out['grazing']['lnpost']
    return out


R = (np.arange(400) + 0.5) / 400                       # ring radii of the occulted star


def blocked(z, p, u1, u2):
    """Fraction of a limb-darkened star's light hidden by a dark disc of radius ratio p at separation z."""
    mu = np.sqrt(1 - R ** 2); I = (1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * R
    z = np.maximum(np.asarray(z, float), 1e-9)[:, None]
    c = (R ** 2 + z ** 2 - p ** 2) / (2 * R * z)
    return (np.arccos(np.clip(c, -1, 1)) * I).sum(1) / (np.pi * I.sum())


def binary(checks_only=False):
    t, r, sig, P0, T0ref = load_subset('all')
    u1, u2, _ = claret_prior(); w = 1 / sig ** 2
    n = np.round((t - T0ref) / P0)
    tg = np.arange(0, 0.36, 1 / 1440.)                  # template grid in |t - T0|, one minute

    def shape(aR, b, p, Porb):
        phi = 2 * np.pi * tg / Porb; ci = b / aR
        s = blocked(aR * np.sqrt(np.sin(phi) ** 2 + (ci * np.cos(phi)) ** 2), p, u1, u2)
        return np.convolve(np.pad(s, 1, mode='edge'), [0.25, 0.5, 0.25], 'valid')      # ~2-min exposure

    def linear(m, free_amp):
        """weighted least squares for baseline (and amplitude, constrained to 0..1 of the shape)"""
        if not free_amp:
            f0 = np.sum(w * (r + m)) / np.sum(w); return np.sum(w * (r + m - f0) ** 2), 1.0, f0
        W = w.sum(); mm = np.sum(w * m) / W; rm = np.sum(w * r) / W
        A = float(np.clip(-np.sum(w * (m - mm) * (r - rm)) / np.sum(w * (m - mm) ** 2), 0, 1))
        f0 = rm + A * mm; return np.sum(w * (r + A * m - f0) ** 2), A, f0

    aR_of = lambda rho, Porb, nstar: (G_CGS * nstar * rho * (Porb * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)

    def chi_eb(x, full=False, fraction=None):
        dP, dT, b, lr = x; rho = 10 ** lr
        if not (0 <= b < 2 and 0.5 < rho < 50 and abs(dP) < 1e-4 and abs(dT) < 0.02): return 1e30
        s = shape(aR_of(rho, 2 * (P0 + dP), 2), b, 1.0, 2 * (P0 + dP)) / 2              # share of the pair's light
        m = np.interp(np.abs(t - T0ref - dT - n * (P0 + dP)), tg, s)
        if fraction is None:
            c, A, f0 = linear(m, True)
        else:
            c, _, f0 = linear(fraction * m, False)
            A = fraction
        return dict(chi2=c, light_fraction=A, f0=f0, b=b, rho=rho, P_bin=2 * (P0 + dP), T0=T0ref + dT,
                    mid_depth_ppm=1e6 * A * s[0], duration_h=48 * tg[s > 0].max()) if full else c

    def chi_pl(x, full=False):
        dP, dT, b, lr, k = x; rho = 10 ** lr
        if not (0 <= b < 1 - k and 0.005 < k < 0.1 and 1e-2 < rho < 50 and abs(dP) < 1e-4 and abs(dT) < 0.02): return 1e30
        s = shape(aR_of(rho, P0 + dP, 1), b, k, P0 + dP)
        c, _, f0 = linear(np.interp(np.abs(t - T0ref - dT - n * (P0 + dP)), tg, s), False)
        return dict(chi2=c, k=k, f0=f0, b=b, rho=rho, P=P0 + dP, T0=T0ref + dT, mid_depth_ppm=1e6 * s[0],
                    duration_h=48 * tg[s > 0].max()) if full else c

    def best(fun, starts):
        sols = []
        for x in starts:
            for _ in range(3): x = minimize(fun, x, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-8, fatol=1e-4)).x
            sols.append(x)
        return fun(min(sols, key=fun), full=True)

    const = np.sum(w * (r - np.sum(w * r) / np.sum(w)) ** 2)
    dT0 = [3e-5, 3.5e-3]
    if checks_only:
        # Does the long eclipse require the earlier midpoint of the free binary fit?
        free = json.loads((ROOT / "data/fit/alt_models.json").read_text())["binary"]["equal_binary"]
        nominal = [3.9620626 - P0, 2560.94480 - T0ref, free["b"], np.log10(free["rho"])]
        checks = {"table4_timing": chi_eb(nominal, full=True)}
        # Illustrative slices through the degeneracy between dilution and grazing geometry.
        # Include the lower density boundary as a starting point for each fraction.
        for fraction, impact in ((0.1, 1.8), (1.0, 1.95)):
            def at_fraction(x, full=False):
                if not 2 <= 10 ** x[3] <= 12:
                    return 1e30
                return chi_eb(x, full, fraction)

            checks[f"fraction_{fraction}"] = best(at_fraction, [
                dT0 + [impact, np.log10(rho)] for rho in (2., 2.6, 5.6)
            ])
        return checks

    out = dict(chi2_constant=const, n_points=int(len(t)),
               planet_nongrazing=best(chi_pl, [dT0 + [b, lr, 0.033] for b in (0.1, 0.5, 0.8) for lr in (0.0, 0.4)]),
               equal_binary=best(chi_eb, [dT0 + [b, lr] for b in (0.2, 0.6, 1.0, 1.4) for lr in (0.4, 0.75, 1.2)]))
    out['equal_binary_rho_5.6'] = best(lambda x, full=False: chi_eb([*x, np.log10(5.6)], full), [dT0 + [b] for b in (0.2, 0.6, 1.0, 1.4)])
    for m in ('planet_nongrazing', 'equal_binary', 'equal_binary_rho_5.6'): out[m]['dchi2_vs_constant'] = const - out[m]['chi2']
    print(json.dumps(out, indent=1), flush=True)
    return out


if __name__ == '__main__':
    if sys.argv[1] == '--binary-checks':
        save_json(binary(checks_only=True), sys.argv[2])
        sys.exit()
    res = dict(binary=binary(), grazing_all=grazing('all'), **{'grazing_S1-69': grazing('S1-69')})
    for k in ('grazing_all', 'grazing_S1-69'): print(k, 'delta lnp', res[k]['delta_lnp_nongrazing_minus_grazing'])
    save_json(res, sys.argv[1])
