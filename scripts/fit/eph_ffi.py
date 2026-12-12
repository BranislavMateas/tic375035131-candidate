"""Retrospective ephemeris fitted to FFI fluxes (S1-69, the search data): batman+emcee fit with beta-inflated errors
(beta per season group = empirical-null std / white error of the box depth, from signif.py on the FFI data),
plus a bootstrap over transit epochs of maximum-likelihood fits. Writes eph_ffionly.json to TIC_FIT_OUT.
usage: eph_ffi.py [method] [--replay]  (--replay uses archived MCMC draws)"""
import argparse
from common import *
import fitlib
from fitlib import NAMES, run_mcmc, derived, summarize
from tmodel import claret_prior, u_to_q

GROUPS = {'S1-13': (1, 13), 'S27-39': (27, 39), 'S62-69': (62, 69), 'S87-98': (87, 98)}


def group_beta(sig_json, s):
    with open(sig_json) as fh:
        nul = json.load(fh)['null']
    beta = np.ones(len(s)); used = {}
    for g, (lo, hi) in GROUPS.items():
        m = (s >= lo) & (s <= hi)
        if m.any() and g in nul:
            beta[m] = max(1.0, nul[g]['null_std_over_white']); used[g] = float(beta[m][0])
    return beta, used


def boot_one(seed):
    G = fitlib.G
    rng = np.random.default_rng(seed)
    ep = G['ep_all']; ue = np.unique(ep)
    pick = rng.choice(ue, len(ue), replace=True)
    idx = np.concatenate([G['ep_index'][e] for e in pick])
    for k in ('t', 'r', 'sig', 'expo'): G[k] = G[k + '_all'][idx]
    from scipy.optimize import minimize
    x0 = G['x0']
    r = minimize(fitlib.negll, x0, method='Nelder-Mead', options=dict(maxiter=6000, maxfev=6000, xatol=1e-9, fatol=1e-4))
    r = minimize(fitlib.negll, r.x, method='Nelder-Mead', options=dict(maxiter=6000, maxfev=6000, xatol=1e-9, fatol=1e-4))
    return r.x


def boot_init(fn, free, x0):
    fitlib.init_worker(fn); G = fitlib.G; G['free'] = free; G['x0'] = np.array(x0)
    if 'in' in G:
        raise ValueError('Bootstrap requires uncached FFI timing input')
    G['ep_all'] = np.round((G['t'] - G['T0ref']) / G['Pref']).astype(int)
    for k in ('t', 'r', 'sig', 'expo'): G[k + '_all'] = G[k].copy()
    G['ep_index'] = {e: np.where(G['ep_all'] == e)[0] for e in np.unique(G['ep_all'])}


def prepare_inputs(inputs, output, method):
    """Build the original broad-prior FFI likelihood and its fixed-LD bootstrap."""
    with np.load(inputs / f'lc_ffi_{method}_search.npz') as z:
        t, r, e, s = z['t'], z['f'], z['err'], z['sector']
    beta, used = group_beta(f'{inputs}/signif_ffi_{method}_search.json', s)
    P0, T00 = P_SEARCH, T0_SEARCH
    win = np.abs(phase_dt(t, P0, T00)) < 0.35
    t, r, e, s, beta = t[win], r[win], e[win], s[win], beta[win]
    expo = np.where(s <= 13, 30.0, 10.0)
    n = epoch(t, P0, T00); w = 1 / e ** 2
    Nmid = int(np.round(np.sum(w * n) / np.sum(w)))
    T0ref = T00 + Nmid * P0
    u1m, u2m, _ = claret_prior(); q1m, q2m = u_to_q(u1m, u2m)
    infile = output / 'fitin_ffi_eph.npz'
    bootfile = output / 'fitin_ffi_eph_boot.npz'
    data = dict(t=t, r=r, sig=e * beta, expo=expo, Pref=P0, T0ref=T0ref,
                ffi_timing=True, gauss_json=json.dumps({}))
    np.savez(infile, **data, ldprior=True, fixed_json=json.dumps({}))
    fixed = {'q1': q1m, 'q2': q2m, 'jit': 0.0}
    np.savez(bootfile, **data, ldprior=False, fixed_json=json.dumps(fixed))
    return infile, bootfile, used, Nmid, T0ref, len(t)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('method', nargs='?', default='pw_bw03')
    parser.add_argument('--replay', action='store_true')
    args = parser.parse_args()
    method = args.method
    archive = ROOT / 'data/fit'
    # Never overwrite the published draws by default.
    if 'TIC_FIT_OUT' not in os.environ:
        OUT = ROOT / 'local/fit'
    inputs = archive if args.replay else Path(OUT)
    if not (inputs / f'lc_ffi_{method}_search.npz').exists():
        inputs = archive
    if args.replay and method != 'pw_bw03':
        parser.error('Only pw_bw03 has archived FFI draws')
    Path(OUT).mkdir(exist_ok=True, parents=True)
    infile, infile2, used, Nmid, T0ref, npoints = prepare_inputs(inputs, Path(OUT), method)
    u1m, u2m, _ = claret_prior()
    q1m, q2m = u_to_q(u1m, u2m)
    log = open(f'{OUT}/eph_ffi.log', 'w')
    def L(x): print(x, flush=True); log.write(x + '\n'); log.flush()
    L(f'FFI eph fit: {npoints} points, beta per group {used}, Nmid={Nmid}, T0ref={T0ref:.5f}, LD prior u=({u1m:.3f},{u2m:.3f})')
    free = NAMES
    start = [P_SEARCH, T0ref, 0.032, 0.3, np.log10(5.0), q1m, q2m, 0.0, 1e-4]
    if args.replay:
        with np.load(archive / 'chain_ffi_eph.npz') as chain:
            if list(chain['names']) != free:
                raise ValueError('Unexpected parameter order')
            flat = chain['flat']
        with open(archive / 'eph_ffionly.json') as fh:
            mcmc = json.load(fh)['mcmc']
        fitlib.init_worker(infile)
        if len(flat) != mcmc['nsamples'] or not all(np.isfinite(fitlib.lnprob(x)) for x in flat):
            raise ValueError('Archived FFI samples incompatible with the model')
    else:
        res = run_mcmc(infile, start, free, nwalkers=40, maxsteps=40000, chunk=2000, log=L)
        flat = res['flat']
        mcmc = dict(nsteps=res['nsteps'], burn=res['burn'], thin=res['thin'], tau=list(map(float, res['tau'])),
                    converged=res['converged'], acc=res['acc'], nsamples=len(flat))
        np.savez(f'{OUT}/chain_ffi_eph.npz', flat=flat, names=np.array(free))
    d = derived(flat, free, {})
    S = summarize(d)
    P = flat[:, 0]; T0 = flat[:, 1]
    cov = float(np.cov(P, T0)[0, 1])
    out = dict(method=method, Nmid=Nmid, P=float(np.median(P)), T0=float(np.median(T0)), eP=float(np.std(P)),
               eT0=float(np.std(T0)), cov=cov, corr=float(np.corrcoef(P, T0)[0, 1]), beta_groups=used,
               mcmc=mcmc, posterior=S, timing_prior_half_width_days=dict(zip(('P', 'T0'), fitlib.FFI_TIMING_LIMITS)),
               mask_seed='preliminary all-sector two-minute refinement', mask_duration_h=T14_H)
    L(f"MCMC: P={out['P']:.7f}+-{out['eP']:.7f}  T0={out['T0']:.5f}+-{out['eT0']:.5f} corr={out['corr']:.2f}")
    # ---- bootstrap over epochs (ML fits, LD fixed at Claret means, jitter 0)
    import multiprocessing as mp
    bfree = ['P', 'T0', 'k', 'b', 'log10rho', 'f0']
    x0 = [out['P'], out['T0'], S['k']['med'], min(S['b']['med'], 0.8), S['log10rho']['med'], S['f0']['med']]
    nb = 300
    with mp.get_context('spawn').Pool(6, initializer=boot_init, initargs=(infile2, bfree, x0)) as pool:
        B = np.array(pool.map(boot_one, range(1000, 1000 + nb), chunksize=5))
    bP, bT = B[:, 0], B[:, 1]
    ok = (np.abs(bP - out['P']) < 1e-3) & (np.abs(bT - out['T0']) < 0.05)
    if not np.all(np.isfinite(B)) or ok.sum() < 2 or np.ptp(bP[ok]) == 0 or np.ptp(bT[ok]) == 0:
        raise RuntimeError('Degenerate FFI bootstrap')
    np.save(f'{OUT}/boot_ffi_eph.npy', B)
    out['bootstrap'] = dict(n=int(nb), n_ok=int(ok.sum()), eP=float(np.std(bP[ok])), eT0=float(np.std(bT[ok])),
                            cov=float(np.cov(bP[ok], bT[ok])[0, 1]),
                            eP_robust=float(1.4826 * np.median(np.abs(bP[ok] - np.median(bP[ok])))),
                            eT0_robust=float(1.4826 * np.median(np.abs(bT[ok] - np.median(bT[ok])))))
    L(f"bootstrap: eP={out['bootstrap']['eP']:.7f} eT0={out['bootstrap']['eT0']:.5f} (robust {out['bootstrap']['eP_robust']:.7f}, {out['bootstrap']['eT0_robust']:.5f}) n_ok={ok.sum()}")
    # The adopted timing covariance is always from MCMC. The bootstrap is diagnostic.
    out['adopted'] = 'mcmc'
    # Only the list of observed late epochs is needed for uncertainty propagation.
    late_file = inputs / f'lc_2min_{method}_search.npz'
    if not late_file.exists():
        late_file = archive / 'lc_2min_pw_bw03_ffionly.npz'
    with np.load(late_file) as t2:
        tt = t2['t'][t2['sector'] >= 87]
    nn = np.unique(np.round((tt - out['T0']) / out['P']))
    sig = np.sqrt(out['eT0'] ** 2 + (nn * out['eP']) ** 2 + 2 * nn * out['cov'])
    out['pred_S87_98'] = dict(epochs=[int(nn.min()), int(nn.max())], sigma_min=[float(sig.min() * 1440), float(sig.max() * 1440)],
                              sigma_min_median=float(np.median(sig) * 1440))
    L(f"pred. mid-transit sigma in S87-98: {sig.min()*1440:.1f}-{sig.max()*1440:.1f} min (epochs {nn.min():.0f}-{nn.max():.0f})")
    save_json(out, f'{OUT}/eph_ffionly.json')
    L(json.dumps({k: S[k] for k in ('k', 'b', 'rho', 'T14_h', 'depth_ppm', 'jit', 'f0')}, default=float))
    log.close()
