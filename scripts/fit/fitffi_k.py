"""Depth consistency check: fit the TESS-SPOC FFI light curve (S1-69; 30-min S1-13, 10-min S27-69, model
integrated over the exposure) for k with the geometry (P, T0, b, rho*, q1, q2) fixed at the posterior medians of
the 2-min fit. Free: k, f0, jitter.  usage: fitffi_k.py <method>"""
import sys
sys.path.insert(0, '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit')
from common import *
from fitlib import run_mcmc, derived, summarize
from eph_ffi import group_beta

if __name__ == '__main__':
    method = sys.argv[1] if len(sys.argv) > 1 else 'pw_bw03'
    fn_ng = f'{OUT}/fit_2min_{method}_all_null_ng.json'
    S = json.load(open(fn_ng if os.path.exists(fn_ng) else f'{OUT}/fit_2min_{method}_all_null.json'))['posterior']
    fixed = {x: S[x]['med'] for x in ('P', 'T0', 'b', 'log10rho', 'q1', 'q2')}
    z = np.load(f'{OUT}/lc_ffi_{method}_ffionly.npz')
    t, r, e, s = z['t'], z['f'], z['err'], z['sector']
    beta, used = group_beta(f'{OUT}/signif_ffi_{method}_ffionly.json', s)
    win = np.abs(phase_dt(t, fixed['P'], fixed['T0'])) < 0.35
    t, r, e, s, beta = t[win], r[win], e[win], s[win], beta[win]
    expo = np.where(s <= 13, 30.0, 10.0)
    out = {}
    for sub, sel in (('S1-69', np.ones(len(t), bool)), ('S1-13', s <= 13), ('S27-69', s >= 27)):
        infile = f'{OUT}/fitin_ffi_k_{sub}.npz'
        np.savez(infile, t=t[sel], r=r[sel], sig=(e * beta)[sel], expo=expo[sel], Pref=fixed['P'], T0ref=fixed['T0'],
                 ldprior=False, fixed_json=json.dumps(fixed), gauss_json=json.dumps({}))
        free = ['k', 'f0', 'jit']
        res = run_mcmc(infile, [S['k']['med'], 0.0, 1e-4], free, nwalkers=24, maxsteps=20000, chunk=2000, nproc=6,
                       log=print)
        d = derived(res['flat'], free, fixed)
        out[sub] = dict(posterior=summarize(d, keys=['k', 'k2_ppm', 'depth_ppm', 'f0', 'jit']), beta=used,
                        npoints=int(sel.sum()), converged=res['converged'], nsteps=res['nsteps'],
                        tau=list(map(float, res['tau'])))
        p = out[sub]['posterior']
        print(sub, f"k={p['k']['med']:.4f}+{p['k']['hi']:.4f}-{p['k']['lo']:.4f} depth={p['depth_ppm']['med']:.0f}+{p['depth_ppm']['hi']:.0f}-{p['depth_ppm']['lo']:.0f}", flush=True)
    out['fixed_geometry'] = fixed
    out['twomin_k'] = S['k']; out['twomin_depth_ppm'] = S['depth_ppm']
    save_json(out, f'{OUT}/fit_ffi_k_{method}.json')
