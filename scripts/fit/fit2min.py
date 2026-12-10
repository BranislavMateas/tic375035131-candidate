"""batman+emcee fit of the detrended SPOC 2-min data.
usage: fit2min.py <method> <subset: all|S1-69> <betamode: null|out> [maxsteps]
betamode null: per-season-group inflation = empirical-null std / white error of the in-transit box (signif.py)
betamode out : single time-averaging beta of out-of-mask residuals at 1-2 h (prep.py)"""
import sys
sys.path.insert(0, '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit')
from common import *
from fitlib import NAMES_T14 as NAMES, run_mcmc, derived, summarize
from tmodel import claret_prior, u_to_q
from eph_ffi import group_beta
from prep import get_eph

if __name__ == '__main__':
    method, subset, betamode = sys.argv[1], sys.argv[2], sys.argv[3]
    maxsteps = int(sys.argv[4]) if len(sys.argv) > 4 else 40000
    nongrazing = len(sys.argv) > 6 and sys.argv[6] == 'nongrazing'
    tag = f'2min_{method}_{subset}_{betamode}' + ('_ng' if nongrazing else '')
    z = np.load(f'{OUT}/lc_2min_{method}_ffionly.npz')
    t, r, e, s = z['t'], z['f'], z['err'], z['sector']
    if betamode == 'null':
        beta, used = group_beta(f'{OUT}/signif_2min_{method}_ffionly.json', s)
    else:
        b0 = json.load(open(f'{OUT}/detrend_stats_2min_ffionly.json'))[method]['beta_1to2h']
        beta = np.full(len(t), max(1.0, b0)); used = {'all': b0}
    P0, T00 = get_eph('ffionly')[:2]
    win = np.abs(phase_dt(t, P0, T00)) < 0.35
    if subset == 'S1-69': win &= s <= 69
    t, r, e, s, beta = t[win], r[win], e[win], s[win], beta[win]
    n = epoch(t, P0, T00); w = 1 / e ** 2
    Nmid = int(np.round(np.sum(w * n) / np.sum(w)))
    T0ref = T00 + Nmid * P0
    u1m, u2m, _ = claret_prior(); q1m, q2m = u_to_q(u1m, u2m)
    infile = f'{OUT}/fitin_{tag}.npz'
    np.savez(infile, t=t, r=r, sig=e * beta, expo=np.full(len(t), 2.0), Pref=P0, T0ref=T0ref, ldprior=True,
             fixed_json=json.dumps({}), gauss_json=json.dumps({}), nongrazing=nongrazing)
    log = open(f'{OUT}/fit_{tag}.log', 'w')
    def L(x): print(x, flush=True); log.write(x + '\n'); log.flush()
    L(f'{tag}: {len(t)} points in +-0.35 d windows, {len(np.unique(n))} epochs, beta {used}, Nmid={Nmid}, '
      f'T0ref={T0ref:.5f}, LD prior u1={u1m:.3f} u2={u2m:.3f} (sigma 0.1)')
    start = [P0, T0ref, 0.032, 0.3, 2.25 / 24, q1m, q2m, 0.0, 1e-4]
    strict = len(sys.argv) > 5 and sys.argv[5] == 'strict'
    if strict and nongrazing:
        res = run_mcmc(infile, start, NAMES, nwalkers=40, maxsteps=maxsteps, chunk=2000, log=L, minsteps=12000, tau_rtol=0.05)
    elif strict:   # >=20000 steps, >50 tau, and every tau changed by <5% since the previous check
        res = run_mcmc(infile, start, NAMES, nwalkers=40, maxsteps=maxsteps, chunk=2000, log=L, minsteps=20000, tau_rtol=0.05)
    else:
        res = run_mcmc(infile, start, NAMES, nwalkers=40, maxsteps=maxsteps, chunk=2000, log=L)
    flat = res['flat']
    d = derived(flat, NAMES, {})
    S = summarize(d)
    # T0 propagated to the epoch nearest BTJD 2291.52 (earlier reference epoch)
    nshift = np.round((2291.52 - d['T0']) / d['P'])
    T0_2291 = d['T0'] + nshift * d['P']
    S['T0_2291'] = summarize({'x': T0_2291})['x']; S['T0_2291']['epoch_shift'] = int(np.median(nshift))
    S['corr_P_T0'] = float(np.corrcoef(d['P'], d['T0'])[0, 1])
    meta = dict(tag=tag, npoints=int(len(t)), nepochs=int(len(np.unique(n))), beta=used, Nmid=Nmid,
                ld_prior=[u1m, u2m, 0.1], nsteps=res['nsteps'], burn=res['burn'], thin=res['thin'],
                tau=list(map(float, res['tau'])), converged=res['converged'], acc=res['acc'], nsamples=len(flat),
                nwalkers=res['nwalkers'], steps_over_taumax=float(res['nsteps'] / np.max(res['tau'])),
                tau_stable=res.get('tau_stable'), sampler='emcee, moves DE 0.7 / DE-snooker 0.1 / stretch 0.2')
    save_json(dict(meta=meta, posterior=S), f'{OUT}/fit_{tag}.json')
    np.savez(f'{OUT}/post_{tag}.npz', **{k: np.asarray(v) for k, v in d.items()}, lnp=res['lnp'],
             note='posterior samples; rho in g/cm^3, aR=a/R*, inc in deg, T14/T23 in h, depth/k2 in ppm, jit relative flux')
    for k in ('P', 'T0', 'k', 'b', 'rho', 'aR', 'inc', 'T14_h', 'T23_h', 'Tingress_min', 'depth_ppm', 'k2_ppm', 'q1', 'q2',
              'u1', 'u2', 'jit', 'f0', 'T0_2291'):
        v = S[k]; L(f"{k:12s} {v['med']:.7g} +{v['hi']:.3g} -{v['lo']:.3g}   [2.5%,97.5%]=[{v['p2_5']:.5g},{v['p97_5']:.5g}]")
    L(json.dumps(meta))
