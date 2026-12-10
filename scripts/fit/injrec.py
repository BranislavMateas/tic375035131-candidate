"""Injection-recovery on TIC 375035131 with the original search code (search_orig.py = $R/code/search.py, unmodified)
applied to the FFI light curve (S1-69) with the candidate's in-transit points removed (+-1.5 T14) and batman transits
injected (R*=0.43 Rsun, M*=0.42 Msun, circular, quadratic LD u=(0.15,0.49), exposure-integrated).
Recovery: any search peak with SDE>=9 and |P_rec/P_inj - 1|<0.01 (or at P_inj/2, 2 P_inj).
usage: injrec.py <n_random> <n_candidate_like> """
import sys, os, json, time
sys.path.insert(0, '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit')
import numpy as np

OUTD = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/out/fit'
TMP = '/tmp/claude-1000/-home-braniq--t3-scratch-2026-12-10-goal-prepare-a-short-honest-49af0437/8d0a3c2d-39fa-4f2c-bd3c-9a188d5db0b3/scratchpad/inj'
RS, MS = 0.43, 0.42
RE_RS = 6371.0 / 695700.0


def inject(job):
    import batman
    import search_orig as so
    i, P, rp_re, b, ph = job[:5]
    aR_fix = job[5] if len(job) > 5 else None
    z = np.load('/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/data/lc_ffi/375035131.npz')
    t, f, s = z['t'].astype(float), z['f'].astype(float), z['s'].astype(int)
    eph = json.load(open(f'{OUTD}/eph_ffionly.json'))
    dtc = ((t - eph['T0'] + eph['P'] / 2) % eph['P']) - eph['P'] / 2
    keep = np.abs(dtc) > 1.5 * 2.27 / 24
    t, f, s = t[keep], f[keep], s[keep]
    aR = (MS * (P / 365.25) ** 2) ** (1 / 3) * 215.032 / RS if aR_fix is None else aR_fix
    k = rp_re * RE_RS / RS
    if b >= aR: b = 0.5
    T0 = t[0] + ph * P
    out = np.empty_like(f)
    for expo in (30.0, 10.0):
        m = (s <= 13) if expo == 30.0 else (s > 13)
        if not m.any(): continue
        p = batman.TransitParams(); p.t0 = T0; p.per = P; p.rp = k; p.a = aR; p.inc = np.degrees(np.arccos(b / aR))
        p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.15, 0.49]
        mm = batman.TransitModel(p, t[m], supersample_factor=7, exp_time=expo / 1440.)
        out[m] = f[m] * mm.light_curve(p)
    fn = f'{TMP}/inj_{i}.npz'
    np.savez(fn, t=t, f=out, s=s)
    t1 = time.time()
    r = so.run(fn, 0.430774, 0.425738)
    os.remove(fn)
    rec = False; best = None
    for pk in r['peaks']:
        if pk['sde'] < 9: continue
        for fac in (1.0, 0.5, 2.0):
            if abs(pk['P'] / (P * fac) - 1) < 0.01:
                rec = True; best = pk; break
        if rec: break
    return dict(i=i, P=P, rp_re=rp_re, k=k, b=b, aR=aR, depth_ppm_approx=k ** 2 * 1e6, T0=T0, recovered=rec,
                peaks=r['peaks'], runtime=time.time() - t1)


if __name__ == '__main__':
    import multiprocessing as mp
    os.makedirs(TMP, exist_ok=True)
    nr, nc = int(sys.argv[1]), int(sys.argv[2])
    rng = np.random.default_rng(7)
    jobs = []
    for i in range(nr):
        jobs.append((i, float(np.exp(rng.uniform(np.log(1.0), np.log(20.0)))), float(rng.uniform(0.8, 3.0)),
                     float(rng.uniform(0, 0.9)), float(rng.uniform(0, 1))))
    fn_ng = f'{OUTD}/fit_2min_pw_bw03_all_null_ng.json'
    fit = json.load(open(fn_ng if os.path.exists(fn_ng) else f'{OUTD}/fit_2min_pw_bw03_all_null.json'))['posterior']
    rp_c = fit['k']['med'] * RS / RE_RS
    for j in range(nc):
        jobs.append((1000 + j, 3.962056, float(rp_c), float(min(fit['b']['med'], 0.9)), float(rng.uniform(0.15, 0.85)),
                     float(fit['aR']['med'])))   # candidate-like: fitted k, b, a/R* (same duration as observed)
    res = []
    with mp.get_context('spawn').Pool(6) as pool, open(f'{OUTD}/injrec.jsonl', 'w') as fo:
        for r in pool.imap_unordered(inject, jobs):
            fo.write(json.dumps(r) + '\n'); fo.flush(); res.append(r)
            print(r['i'], round(r['P'], 3), round(r['rp_re'], 2), r['recovered'], round(r['runtime']), flush=True)
    R = [r for r in res if r['i'] < 1000]; C = [r for r in res if r['i'] >= 1000]
    summ = dict(n_random=len(R), frac_random=float(np.mean([r['recovered'] for r in R])) if R else None,
                n_candlike=len(C), frac_candlike=float(np.mean([r['recovered'] for r in C])) if C else None,
                candlike_rp_re=float(rp_c), candlike_depth_ppm=float((rp_c * RE_RS / RS) ** 2 * 1e6))
    json.dump(summ, open(f'{OUTD}/injrec_summary.json', 'w'), indent=1)
    print(summ)
