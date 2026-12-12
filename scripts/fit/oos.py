"""Retrospective test in SPOC 2-min S87-98 (never searched): timing from the fitted FFI ephemeris (S1-69),
transit shape from the batman fit to 2-min S1-69. Measures (a) template amplitude at the predicted times
(only free parameter: amplitude), (b) chi2 of the zero-free-parameter prediction vs. no transit,
(c) a common time offset scan. Empirical nulls from masked null windows (same detrending, window masked).
usage: oos.py <method>"""
import sys
from common import *
import signif
from tmodel import GridLC, aR_from_rho, q_to_u

DTS = np.arange(-90, 90.01, 0.5) / 1440.     # common time-offset grid [d]
TPL = {}


def template_index(z, which):
    """Select the highest-scoring stored draw within the requested geometry."""
    if which == 'map':  # Historical name for the unrestricted sample maximum.
        valid = np.isfinite(z['lnp'])
    elif which in ('grazing', 'nongrazing'):
        edge = 1 - z['k']
        valid = (z['b'] >= edge if which == 'grazing' else z['b'] < edge)
        valid &= np.isfinite(z['lnp'])
    else:
        raise ValueError(f'Unknown template {which!r}')
    if not valid.any():
        raise ValueError(f'No finite {which} draw in S1-69 chain')
    return int(np.argmax(np.where(valid, z['lnp'], -np.inf)))


def make_template(method, which='map'):
    """Build the two-minute S1-69 template from an archived posterior draw."""
    z = np.load(f'{OUT}/post_2min_{method}_S1-69_null.npz')
    eph = json.load(open(f'{OUT}/eph_ffionly.json'))
    i = template_index(z, which)
    k, b, lr, q1, q2 = (float(z[x][i]) for x in ('k', 'b', 'log10rho', 'q1', 'q2'))
    P = eph['P']; aR = aR_from_rho(10 ** lr, P); inc = np.degrees(np.arccos(b / aR)); u1, u2 = q_to_u(q1, q2)
    lc = GridLC(); cv = lc.curves(P, k, aR, inc, u1, u2)
    return lc.tg, cv[2.0] - 1.0, dict(k=k, b=b, log10rho=lr, q1=q1, q2=q2, P=P, T0=eph['T0'], which=which,
                                      lnp=float(z['lnp'][i]), T14_h=float(z['T14_h'][i]))


def amp_scan(t, r, w, P, T0, off, tg, m0):
    """amplitude A(dt) (model = A*m) and chi2 improvement over A=0 for each time offset; white weights w."""
    dtt = phase_dt(t, P, T0, off)
    sel = np.abs(dtt) < 0.45
    dtt, rr, ww = dtt[sel], r[sel], w[sel]
    A = np.empty(len(DTS)); E = np.empty(len(DTS)); D = np.empty(len(DTS))
    for i, dd in enumerate(DTS):
        m = np.interp(dtt - dd, tg, m0, left=0, right=0)
        smm = np.sum(ww * m * m); smr = np.sum(ww * m * rr)
        A[i] = smr / smm; E[i] = 1 / np.sqrt(smm); D[i] = smr ** 2 / smm     # chi2(A=0) - chi2(A_best)
    i0 = np.argmin(np.abs(DTS))
    m = np.interp(dtt, tg, m0, left=0, right=0)
    dchi_pred = np.sum(ww * rr ** 2) - np.sum(ww * (rr - m) ** 2)            # chi2(no transit) - chi2(prediction)
    return A, E, D, i0, dchi_pred


def run_group(offsets):
    offs = [0.0, 0.5] + list(offsets)
    t, f, e, s = signif.detrend_all(offs)
    w = 1 / e ** 2; P, T0 = TPL['P'], TPL['T0']
    out = []
    for o in offsets:
        row = {}
        for k, sel in (('S87-98', s >= 87), ('all', np.ones(len(s), bool))):
            A, E, D, i0, dp = amp_scan(t[sel], f[sel], w[sel], P, T0, o, TPL['tg'], TPL['m0'])
            row[k] = dict(A0=A[i0], E0=E[i0], Amax=A.max(), Dmax=D.max(), dt_best=DTS[np.argmax(D)] * 1440, dchi_pred=dp)
        out.append(row)
    return out


def init(ds, method, ephname, gpfile, which):
    signif.init(ds, method, ephname, gpfile)
    tg, m0, info = make_template(method, which)
    TPL.update(tg=tg, m0=m0, P=info['P'], T0=info['T0'])


if __name__ == '__main__':
    method = sys.argv[1] if len(sys.argv) > 1 else 'pw_bw03'
    which = sys.argv[2] if len(sys.argv) > 2 else 'map'
    eph = json.load(open(f'{OUT}/eph_ffionly.json'))
    tg, m0, info = make_template(method, which)
    TPL.update(tg=tg, m0=m0, P=info['P'], T0=info['T0'])
    z = np.load(f'{OUT}/lc_2min_{method}_ffionly.npz')
    t, r, e, s = z['t'], z['f'], z['err'], z['sector']
    sig = json.load(open(f'{OUT}/signif_2min_{method}_ffionly.json'))['null']
    res = dict(method=method, template=info, template_depth_ppm=float(-m0.min() * 1e6))
    for k, sel in (('S87-98', s >= 87), ('all', np.ones(len(s), bool))):
        w = 1 / e[sel] ** 2
        A, E, D, i0, dp = amp_scan(t[sel], r[sel], w, info['P'], info['T0'], 0.0, tg, m0)
        ib = np.argmax(D)
        # profile-likelihood interval of the offset (white errors), then scaled by beta (null/white of box)
        beta = sig[k]['null_std_over_white']
        Dn = D / beta ** 2
        okk = Dn >= Dn[ib] - 1
        lo, hi = DTS[okk].min() * 1440, DTS[okk].max() * 1440
        res[k] = dict(A_pred=float(A[i0]), A_white_err=float(E[i0]), beta=beta, A_err_beta=float(E[i0] * beta),
                      depth_at_pred_ppm=float(A[i0] * -m0.min() * 1e6), dchi2_pred_white=float(dp),
                      dchi2_pred_beta=float(dp / beta ** 2),
                      dt_best_min=float(DTS[ib] * 1440), dt_1sig_beta_min=[float(lo), float(hi)],
                      A_at_best=float(A[ib]), dchi2_best_white=float(D[ib]))
        np.savez(f'{OUT}/oos_scan_{k}_{which}.npz', dts_min=DTS * 1440, A=A, E=E, D=D)
    # predicted timing uncertainty in S87-98
    tt = t[s >= 87]; nn = np.unique(np.round((tt - eph['T0']) / eph['P']))
    sp = np.sqrt(eph['eT0'] ** 2 + (nn * eph['eP']) ** 2 + 2 * nn * eph['cov']) * 1440
    res['pred_sigma_min'] = [float(sp.min()), float(np.median(sp)), float(sp.max())]
    # ---- empirical nulls (masked null windows)
    import multiprocessing as mp
    grid = np.linspace(0.06, 0.94, int(round(600 * 0.88 / 0.78)))
    grid = grid[np.abs(grid - 0.5) >= 0.05]
    ng = int(np.ceil(len(grid) / 4)); groups = [grid[i::ng] for i in range(ng)]
    gpfile = f'{OUT}/gp_params_2min_ffionly.json'
    with mp.get_context('spawn').Pool(6, initializer=init, initargs=('2min', method, 'ffionly', gpfile, which)) as pool:
        outs = pool.map(run_group, groups, chunksize=1)
    rows = sum(outs, [])
    for k in ('S87-98', 'all'):
        A0 = np.array([x[k]['A0'] for x in rows]); Dm = np.array([x[k]['Dmax'] for x in rows])
        dpn = np.array([x[k]['dchi_pred'] for x in rows])
        a = res[k]['A_pred']
        res[k]['null'] = dict(n=int(len(A0)), A_mean=float(A0.mean()), A_std=float(A0.std()), A_max=float(A0.max()),
                              sigma_emp_A=float((a - A0.mean()) / A0.std()),
                              p_A=float((np.sum(A0 >= a) + 1) / (len(A0) + 1)),
                              dchi_pred_null_max=float(dpn.max()), p_dchi_pred=float((np.sum(dpn >= res[k]['dchi2_pred_white']) + 1) / (len(dpn) + 1)),
                              Dmax_null_max=float(Dm.max()), p_Dmax=float((np.sum(Dm >= res[k]['dchi2_best_white']) + 1) / (len(Dm) + 1)))
        np.savez(f'{OUT}/oos_null_{k}_{which}.npz', A0=A0, Dmax=Dm, dchi_pred=dpn)
    save_json(res, f'{OUT}/oos_{method}_{which}.json')
    print(json.dumps(res, indent=1, default=float))
