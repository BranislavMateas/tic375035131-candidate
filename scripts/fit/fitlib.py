"""batman + emcee transit fit (circular orbit, quadratic LD in Kipping q1,q2 with Claret-2017 Gaussian priors on
u1,u2, sigma=0.1; jitter added in quadrature to beta-inflated per-point errors; free flux offset)."""
import time, json
import numpy as np
from tmodel import GridLC, claret_prior, q_to_u, u_to_q, aR_from_rho, durations

NAMES = ['P', 'T0', 'k', 'b', 'log10rho', 'q1', 'q2', 'f0', 'jit']
NAMES_T14 = ['P', 'T0', 'k', 'b', 'T14', 'q1', 'q2', 'f0', 'jit']
FFI_TIMING_LIMITS = (0.01, 0.1)  # days, half-widths for P and T0
G = {}


def init_worker(fn):
    # Workers can be reinitialised for a different data set in the same process.
    G.clear()
    with np.load(fn) as z:
        G.update({key: z[key] for key in z.files})
    G['lc'] = GridLC()
    G['u1m'], G['u2m'], _ = claret_prior()
    G['fixed'] = json.loads(str(G.get('fixed_json', '{}')))
    G['nongrazing'] = bool(G.get('nongrazing', False))
    G['gauss'] = json.loads(str(G.get('gauss_json', '{}')))
    # The original FFI timing run preceded the narrow-prior optimisation.
    # A broad timing prior invalidates both precomputed epochs and window cuts.
    if G.get('ffi_timing', False):
        G['timing_limits'] = FFI_TIMING_LIMITS
        return
    G['timing_limits'] = (1e-4, 0.02)
    dp, dt = G['timing_limits']
    # precomputed epoch numbers (valid while |P-Pref|*max|n| << window; enforced by the prior on P, T0)
    nep = np.round((G['t'] - float(G['T0ref'])) / float(G['Pref']))
    dtr = G['t'] - float(G['T0ref']) - nep * float(G['Pref'])
    # points that can never be in transit (|dt| > T14max/2 + max ephemeris shift): sufficient statistics only
    inner = np.abs(dtr) < 0.125 + dt + dp * np.max(np.abs(nep)) + 0.01
    G['in'] = {k: np.ascontiguousarray(G[k][inner]) for k in ('t', 'r', 'sig', 'expo')}
    G['in']['nep'] = np.ascontiguousarray(nep[inner])
    G['in']['groups'] = {float(e): np.where(G['in']['expo'] == e)[0] for e in np.unique(G['in']['expo'])}
    so = G['sig'][~inner]; ro = G['r'][~inner]
    us, inv = np.unique(so, return_inverse=True)
    G['out_stats'] = (us, np.bincount(inv), np.bincount(inv, ro), np.bincount(inv, ro ** 2))
    G['nep'] = nep


def t14_to_log10rho(T14, P, k, b):
    """circular orbit: a/R* from total duration T14 [d], then rho* [g/cc]; also |d log10rho / d T14|."""
    x = np.pi * T14 / P; s = np.sin(x)
    A = (1 + k) ** 2 - b ** 2
    aR2 = A / s ** 2 + b ** 2
    aR = np.sqrt(aR2)
    rho = 3 * np.pi * aR ** 3 / (6.674e-8 * (P * 86400.) ** 2)
    jac = 3 / np.log(10) / (2 * aR2) * np.abs(A * 2 * np.cos(x) / s ** 3 * np.pi / P)
    return np.log10(rho), jac


def unpack(theta):
    th = dict(zip(G['free'], theta)) if 'free' in G else dict(zip(NAMES, theta))
    full = dict(G['fixed']); full.update(th)
    if 'T14' in full:      # duration parametrisation (better mixing); prior stays uniform in log10 rho
        if not (0 < full['T14'] < 0.5) or not (0 <= full['b'] < 1 + full['k']):
            full['log10rho'] = np.nan; full['_jac'] = np.nan
        else:
            full['log10rho'], full['_jac'] = t14_to_log10rho(full['T14'], full['P'], full['k'], full['b'])
    return full


def lnprior(p):
    if not (0.003 < p['k'] < 0.3): return -np.inf
    if not np.isfinite(p['log10rho']): return -np.inf
    if not (0 <= p['b'] < 1 + p['k']): return -np.inf
    if G.get('nongrazing', False) and not (p['b'] < 1 - p['k']): return -np.inf
    if not (-2 < p['log10rho'] < 2.5): return -np.inf
    if not (0 < p['q1'] < 1 and 0 < p['q2'] < 1): return -np.inf
    if not (-0.01 < p['f0'] < 0.01): return -np.inf
    if not (0 <= p['jit'] < 0.02): return -np.inf
    dp, dt = G['timing_limits']
    if abs(p['P'] - float(G['Pref'])) > dp or abs(p['T0'] - float(G['T0ref'])) > dt: return -np.inf
    if 'T14' in p and not (p['T14'] < 0.25): return -np.inf
    u1, u2 = q_to_u(p['q1'], p['q2'])
    lp = -0.5 * ((u1 - G['u1m']) / 0.1) ** 2 - 0.5 * ((u2 - G['u2m']) / 0.1) ** 2 if G['ldprior'] else 0.0
    for k, (mu, sd) in G['gauss'].items():
        lp += -0.5 * ((p[k] - mu) / sd) ** 2
    if '_jac' in p:
        if not (p['_jac'] > 0): return -np.inf
        lp += np.log(p['_jac'])
    return lp


def model(p, t=None, expo=None):
    aR = aR_from_rho(10 ** p['log10rho'], p['P'])
    if p['b'] >= aR: return None
    inc = np.degrees(np.arccos(p['b'] / aR))
    u1, u2 = q_to_u(p['q1'], p['q2'])
    if t is None and 'in' in G:
        I = G['in']
        dt = I['t'] - p['T0'] - I['nep'] * p['P']
        if len(I['groups']) == 1:
            return G['lc'].eval_fast(dt, {next(iter(I['groups'])): slice(None)}, p['P'], p['k'], aR, inc, u1, u2) - 1 + p['f0']
        return G['lc'].eval_fast(dt, I['groups'], p['P'], p['k'], aR, inc, u1, u2) - 1 + p['f0']
    t = G['t'] if t is None else t; expo = G['expo'] if expo is None else expo
    dt = ((t - p['T0'] + p['P'] / 2) % p['P']) - p['P'] / 2
    return G['lc'].eval(dt, expo, p['P'], p['k'], aR, inc, u1, u2) - 1 + p['f0']


def lnprob(theta):
    p = unpack(theta)
    lp = lnprior(p)
    if not np.isfinite(lp): return -np.inf
    m = model(p)
    if m is None: return -np.inf
    if 'in' in G:
        I = G['in']; var = I['sig'] ** 2 + p['jit'] ** 2
        chi = np.sum((I['r'] - m) ** 2 / var + np.log(var))
        us, n, s1, s2 = G['out_stats']; vo = us ** 2 + p['jit'] ** 2; f0 = p['f0']
        chi += np.sum((s2 - 2 * f0 * s1 + n * f0 ** 2) / vo + n * np.log(vo))
        return lp - 0.5 * chi
    var = G['sig'] ** 2 + p['jit'] ** 2
    return lp - 0.5 * np.sum((G['r'] - m) ** 2 / var + np.log(var))


def negll(theta):
    v = lnprob(theta); return 1e30 if not np.isfinite(v) else -v


def derived(flat, free, fixed):
    """Derived parameters for each sample."""
    import batman
    cols = {n: (flat[:, free.index(n)] if n in free else np.full(len(flat), fixed[n])) for n in NAMES
            if n in free or n in fixed}
    if 'T14' in free:
        cols['log10rho'] = t14_to_log10rho(flat[:, free.index('T14')], cols['P'], cols['k'], cols['b'])[0]
    P = cols['P']; k = cols['k']; b = cols['b']; rho = 10 ** cols['log10rho']
    aR = aR_from_rho(rho, P)
    T14, T23, inc = durations(P, k, aR, b)
    u1, u2 = q_to_u(cols['q1'], cols['q2'])
    # model depth at mid-transit (no exposure smearing)
    pp = batman.TransitParams(); pp.t0 = 0.; pp.per = 4.; pp.rp = 0.03; pp.a = 15.; pp.inc = 89.; pp.ecc = 0.; pp.w = 90.
    pp.limb_dark = 'quadratic'; pp.u = [0.1, 0.4]
    mm = batman.TransitModel(pp, np.array([0.0]))
    depth = np.empty(len(P))
    for i in range(len(P)):
        pp.per = P[i]; pp.rp = k[i]; pp.a = aR[i]; pp.inc = inc[i]; pp.u = [u1[i], u2[i]]
        depth[i] = 1 - mm.light_curve(pp)[0]
    out = dict(cols); out.update(rho=rho, aR=aR, inc=inc, T14_h=T14 * 24, T23_h=T23 * 24,
                                 Tingress_min=(T14 - T23) / 2 * 1440, u1=u1, u2=u2, depth_ppm=depth * 1e6,
                                 k2_ppm=k ** 2 * 1e6)
    return out


def summarize(d, keys=None):
    res = {}
    for k, v in d.items():
        if keys and k not in keys: continue
        v = np.asarray(v, float); v = v[np.isfinite(v)]
        if len(v) == 0: continue
        q = np.percentile(v, [2.5, 16, 50, 84, 97.5])
        res[k] = dict(med=float(q[2]), lo=float(q[2] - q[1]), hi=float(q[3] - q[2]), p2_5=float(q[0]), p97_5=float(q[4]))
    return res


def run_mcmc(infile, start, free, nwalkers=40, maxsteps=40000, chunk=2000, nproc=6, seed=42, log=print,
             mintau_factor=50, minsteps=6000, tau_rtol=None):
    import emcee, multiprocessing as mp
    rng = np.random.default_rng(seed)
    init_worker(infile); G['free'] = free
    # optimise first
    from scipy.optimize import minimize
    x0 = np.array(start, float)
    best = None
    for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
        r = minimize(negll, x0, method=meth, options=dict(maxiter=20000, maxfev=20000, xatol=1e-9, fatol=1e-3))
        x0 = r.x
        if best is None or r.fun < best.fun: best = r
    log(f'optimum: {dict(zip(free, np.round(best.x, 7)))} lnp={-best.fun:.2f}')
    scale = {'P': 2e-6, 'T0': 5e-4, 'k': 1e-3, 'b': 0.05, 'log10rho': 0.05, 'q1': 0.05, 'q2': 0.05, 'f0': 1e-5,
             'jit': 1e-4, 'T14': 0.002}
    p0 = []
    while len(p0) < nwalkers:
        x = best.x + rng.normal(size=len(free)) * np.array([scale[n] for n in free])
        if 'jit' in free: x[free.index('jit')] = abs(x[free.index('jit')])
        if 'b' in free: x[free.index('b')] = abs(x[free.index('b')])
        if np.isfinite(lnprob(x)): p0.append(x)
    p0 = np.array(p0)
    ctx = mp.get_context('spawn')
    with ctx.Pool(nproc, initializer=_init_free, initargs=(infile, free)) as pool:
        moves = [(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.1), (emcee.moves.StretchMove(), 0.2)]
        sampler = emcee.EnsembleSampler(nwalkers, len(free), lnprob, pool=pool, moves=moves)
        sampler.random_state = np.random.RandomState(seed).get_state()
        state = p0; n = 0; tau = None; t1 = time.time(); tau_old = None
        while n < maxsteps:
            state = sampler.run_mcmc(state, chunk, progress=False); n += chunk
            tau = sampler.get_autocorr_time(tol=0)
            log(f'steps {n}: tau max {np.max(tau):.0f} ({dict(zip(free, np.round(tau)))}), acc {np.mean(sampler.acceptance_fraction):.2f}, {time.time()-t1:.0f}s')
            stable = True if tau_rtol is None or tau_old is None else bool(np.all(np.abs(tau - tau_old) / tau < tau_rtol))
            if tau_rtol is not None and tau_old is None: stable = False
            tau_old = tau.copy()
            if n > mintau_factor * np.max(tau) and n >= minsteps and stable: break
    taumax = float(np.max(tau)); burn = int(min(5 * taumax, n / 3)); thin = max(1, int(taumax / 2))
    flat = sampler.get_chain(discard=burn, thin=thin, flat=True)
    lnp = sampler.get_log_prob(discard=burn, thin=thin, flat=True)
    return dict(flat=flat, lnp=lnp, tau=tau, nsteps=n, burn=burn, thin=thin, nwalkers=nwalkers,
                acc=float(np.mean(sampler.acceptance_fraction)), best=best.x, converged=bool(n > mintau_factor * taumax),
                tau_stable=bool(stable) if tau_rtol is not None else None)


def _init_free(fn, free):
    init_worker(fn); G['free'] = free
