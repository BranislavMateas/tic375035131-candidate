"""v2 (lead author, after the interim review): null runs no longer mask phase 0.5 together with the null
windows, and null offsets are kept >= 0.12 in phase from the transit, so masks never collide (in v1 null windows
near phase 0.0/0.5 left short unmasked islands between masks, inflating the null scatter).
Detection significance with an empirical null that treats null windows exactly like the transit window:
for every null phase offset the detrending is redone with that window masked (trend interpolated/predicted
through it), so in-transit and null depths are measured identically.
usage: signif.py <2min|ffi> <method> <eph: search|ffionly> <n_offsets> [tag]
"""
import sys, time
from multiprocessing import Pool
sys.path.insert(0, '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit')
from common import *
from prep import get_eph

SUBSETS = {'all': lambda s: np.ones(len(s), bool),
           'S1-13': lambda s: s <= 13, 'S27-39': lambda s: (s >= 27) & (s <= 39),
           'S62-69': lambda s: (s >= 62) & (s <= 69), 'S87-98': lambda s: s >= 87,
           'S1-69': lambda s: s <= 69}
G = {}


def init(ds, method, ephname, gpfile):
    G['d'] = load_2min() if ds == '2min' else load_ffi()
    G['method'] = method; G['eph'] = get_eph(ephname)
    G['gp'] = None
    if method == 'gp' and gpfile and os.path.exists(gpfile):
        G['gp'] = {int(k): np.array(v) for k, v in json.load(open(gpfile)).items()}


def detrend_all(offsets):
    T, F, E, S = [], [], [], []
    for sec in sorted(G['d']):
        t, f, _ = G['d'][sec]
        mask = make_mask(t, G['eph'], offsets)
        gpp = None if G['gp'] is None else G['gp'].get(sec)
        r, good, sig, info = detrend_sector(t, f, mask, G['method'], gp_params=gpp)
        T.append(t[good]); F.append(r[good]); E.append(np.full(good.sum(), sig)); S.append(np.full(good.sum(), sec))
    return np.concatenate(T), np.concatenate(F), np.concatenate(E), np.concatenate(S)


def run_group(offsets):
    offs = [0.0] + list(offsets)
    t, f, e, s = detrend_all(offs)
    w = 1 / e ** 2; P, T0 = G['eph'][:2]
    out = []
    for o in offsets:
        row = {}
        for k, fn in SUBSETS.items():
            d_, e_, n_ = box_depth(t, f, w, P, T0, off=o, sel=fn(s))
            row[k] = (d_, e_, n_)
            if k in ('all', 'S87-98', 'S1-69'):
                n = np.round((t - T0 - o * P) / P)
                row[k + '_odd'] = box_depth(t, f, w, P, T0, off=o, sel=fn(s) & (n % 2 == 1))
                row[k + '_even'] = box_depth(t, f, w, P, T0, off=o, sel=fn(s) & (n % 2 == 0))
        out.append(row)
    return out


if __name__ == '__main__':
    ds, method, ephname, noff = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    tag = sys.argv[5] if len(sys.argv) > 5 else ''
    gpfile = f'{OUT}/gp_params_{ds}_{ephname}.json'
    init(ds, method, ephname, gpfile)
    P, T0 = G['eph'][:2]
    # ---- main measurement (transit and phase 0.5 masked)
    t, f, e, s = detrend_all([0.0, 0.5]); w = 1 / e ** 2
    res = {'dataset': ds, 'method': method, 'eph': list(G['eph']), 'box_halfwidth_h': BOXHW * 24}
    main = {}
    for k, fn in SUBSETS.items():
        sel = fn(s)
        if sel.sum() == 0: continue
        main[k] = box_depth(t, f, w, P, T0, sel=sel)
        n = epoch(t, P, T0)
        main[k + '_odd'] = box_depth(t, f, w, P, T0, sel=sel & (n % 2 == 1))
        main[k + '_even'] = box_depth(t, f, w, P, T0, sel=sel & (n % 2 == 0))
        main[k + '_ph05'] = box_depth(t, f, w, P, T0, off=0.5, sel=sel)
        intr = np.abs(phase_dt(t, P, T0)) < BOXHW
        main[k + '_ntransits'] = (int(len(np.unique(n[intr & sel]))), 0, 0)
    res['main'] = main
    # per-sector depths (white errors), for plots
    res['per_sector'] = {int(k): box_depth(t, f, w, P, T0, sel=s == k) for k in np.unique(s)}
    # ---- null + phase scan
    grid = np.linspace(0.12, 0.88, noff)
    ng = int(np.ceil(len(grid) / 4))
    groups = [grid[i::ng] for i in range(ng)]                 # 4 offsets per run, ~0.22 apart in phase
    t1 = time.time()
    import multiprocessing as mp   # spawn: fork after numba/wotan use in the parent deadlocked the workers
    with mp.get_context('spawn').Pool(6, initializer=init, initargs=(ds, method, ephname, gpfile)) as pool:
        outs = pool.map(run_group, groups, chunksize=1)
    offs = np.concatenate(groups); rows = sum(outs, [])
    o = np.argsort(offs); offs = offs[o]; rows = [rows[i] for i in o]
    res['null_runtime_s'] = time.time() - t1
    isnull = np.abs(offs - 0.5) >= 0.05
    nulls = {}
    arr = {'offsets': offs, 'isnull': isnull}
    for k in SUBSETS:
        if k not in main: continue
        dd = np.array([r[k][0] for r in rows]); ee = np.array([r[k][1] for r in rows])
        arr[k] = dd; arr[k + '_err'] = ee
        nd = dd[isnull & np.isfinite(dd)]
        d0, e0, n0 = main[k]
        # effective number of independent null windows: phase range / box full width in phase
        neff = (0.76 - 0.10) * P / (2 * BOXHW)
        nulls[k] = dict(depth_ppm=d0 * 1e6, white_err_ppm=e0 * 1e6, snr_white=d0 / e0,
                        null_n=int(len(nd)), null_n_indep_approx=float(neff), null_mean_ppm=float(np.mean(nd) * 1e6),
                        null_std_ppm=float(np.std(nd) * 1e6), null_std_over_white=float(np.std(nd) / e0),
                        sigma_emp=float((d0 - np.mean(nd)) / np.std(nd)), sigma_emp_nomeansub=float(d0 / np.std(nd)),
                        null_max_ppm=float(np.max(nd) * 1e6), null_min_ppm=float(np.min(nd) * 1e6),
                        p_value=float((np.sum(nd >= d0) + 1) / (len(nd) + 1)),
                        p_value_indep_floor=float(1 / (neff + 1)))
        # eccentric-orbit secondary scan over all phases 0.06-0.94 (eclipse = positive depth)
        sc = dd[np.isfinite(dd)]; so = offs[np.isfinite(dd)]
        nulls[k]['scan_max_depth_ppm'] = float(np.max(sc) * 1e6); nulls[k]['scan_max_phase'] = float(so[np.argmax(sc)])
        nulls[k]['scan_max_sigma_emp'] = float((np.max(sc) - np.mean(nd)) / np.std(nd))
        if k + '_odd' in rows[0]:
            od = np.array([r[k + '_odd'][0] for r in rows]); ev = np.array([r[k + '_even'][0] for r in rows])
            arr[k + '_odd'] = od; arr[k + '_even'] = ev
            dn = (od - ev)[isnull & np.isfinite(od - ev)]
            do = main[k + '_odd'][0] - main[k + '_even'][0]
            nulls[k]['odd_minus_even_ppm'] = float(do * 1e6)
            nulls[k]['odd_even_white_err_ppm'] = float(np.hypot(main[k + '_odd'][1], main[k + '_even'][1]) * 1e6)
            nulls[k]['odd_even_null_std_ppm'] = float(np.std(dn) * 1e6)
            nulls[k]['odd_even_sigma_emp'] = float((do - np.mean(dn)) / np.std(dn))
            nulls[k]['odd_even_p_abs'] = float((np.sum(np.abs(dn - np.mean(dn)) >= abs(do - np.mean(dn))) + 1) / (len(dn) + 1))
        win = np.abs(so - 0.5) < 0.05
        if win.any():
            nulls[k]['scan_045_055_max_ppm'] = float(np.max(sc[win]) * 1e6)
            nulls[k]['scan_045_055_max_phase'] = float(so[win][np.argmax(sc[win])])
    res['null'] = nulls
    np.savez(f'{OUT}/null_{ds}_{method}_{ephname}{tag}.npz', **arr)
    save_json(res, f'{OUT}/signif_{ds}_{method}_{ephname}{tag}.json')
    for k, v in nulls.items():
        print(f"{k:7s} depth {v['depth_ppm']:6.0f} +- {v['white_err_ppm']:4.0f} (white {v['snr_white']:.1f}s) | null std "
              f"{v['null_std_ppm']:4.0f} ({v['null_std_over_white']:.2f}x white) mean {v['null_mean_ppm']:5.0f} -> "
              f"{v['sigma_emp']:.1f} s_emp, max null {v['null_max_ppm']:.0f}, p={v['p_value']:.4f} (n={v['null_n']}, "
              f"~{v['null_n_indep_approx']:.0f} indep)")
    for k in ('all', 'S87-98', 'S1-69'):
        if k not in nulls or 'odd_minus_even_ppm' not in nulls[k]: continue
        v = nulls[k]
        print(k, f"odd-even {v['odd_minus_even_ppm']:.0f} +- {v['odd_even_white_err_ppm']:.0f} white, null std {v['odd_even_null_std_ppm']:.0f} -> {v['odd_even_sigma_emp']:.1f} s_emp, p(|.|)={v['odd_even_p_abs']:.3f}")
        print(k, 'odd', np.round(np.array(main[k + '_odd'][:2]) * 1e6), 'even', np.round(np.array(main[k + '_even'][:2]) * 1e6),
              'ph0.5', np.round(np.array(main[k + '_ph05'][:2]) * 1e6), 'ntr', main[k + '_ntransits'][0],
              'scan max', round(nulls[k]['scan_max_depth_ppm']), '@', round(nulls[k]['scan_max_phase'], 3))
    print('null runtime', res['null_runtime_s'])
