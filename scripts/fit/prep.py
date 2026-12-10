"""Light-curve preparation: detrend SPOC 2-min (and FFI) light curves with transit (and phase-0.5) windows
masked, compare detrendings on out-of-mask residual properties, save prepared data.
usage: prep.py <dataset: 2min|ffi> <eph: search|ffionly> [methods comma-separated]
"""
import sys, time
from multiprocessing import Pool
sys.path.insert(0, '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit')
from common import *


def get_eph(name):
    if name == 'search':
        return (P_SEARCH, T0_SEARCH, EP_SEARCH, ET0_SEARCH, 0.0)
    z = json.load(open(f'{OUT}/eph_ffionly.json'))
    return (z['P'], z['T0'], z['eP'], z['eT0'], z['cov'])


def detrend_dataset(d, method, eph, offsets=(0.0, 0.5), gp_params=None):
    T, F, E, S, MK, G = [], [], [], [], [], []
    gpp = {}
    for sec in sorted(d):
        t, f, _ = d[sec]
        mask = make_mask(t, eph, offsets)
        r, good, sig, info = detrend_sector(t, f, mask, method,
                                            gp_params=None if gp_params is None else gp_params.get(sec))
        if 'gp' in info: gpp[sec] = info['gp']
        T.append(t[good]); F.append(r[good]); E.append(np.full(good.sum(), sig)); S.append(np.full(good.sum(), sec))
        MK.append(mask[good])
    return (np.concatenate(T), np.concatenate(F), np.concatenate(E), np.concatenate(S).astype(int),
            np.concatenate(MK), gpp)


def resid_stats(t, f, e, s, mk, cad_min):
    o = ~mk
    out = {}
    out['sigma_point_median_ppm'] = float(np.median([e[s == k][0] for k in np.unique(s)]) * 1e6)
    # point-to-point (white) scatter estimate and ratio to the robust std
    p2p = []
    for k in np.unique(s):
        m = (s == k) & o; x = f[m]
        p2p.append(1.4826 * np.median(np.abs(np.diff(x))) / np.sqrt(2))
    out['p2p_median_ppm'] = float(np.median(p2p) * 1e6)
    beta, rat = beta_factor(t[o], f[o], e[o], s[o],
                            bins_min=tuple(b for b in (60, 75, 90, 105, 120) if b >= 2 * cad_min))
    out['beta_1to2h'] = beta
    out['beta_ratios'] = {str(k): [float(v[0]), float(v[1])] for k, v in rat.items()}
    b2, rat2 = beta_factor(t[o], f[o], e[o], s[o], bins_min=tuple(b for b in (20, 30, 240, 480) if b >= 2 * cad_min))
    out['beta_other'] = {str(k): [float(v[0]), float(v[1])] for k, v in rat2.items()}
    # binned 1-h rms (ppm), pooled, relative per-sector
    rms1h = []
    for k in np.unique(s):
        m = (s == k) & o; tt = t[m]; x = f[m]
        b = np.floor((tt - tt[0]) / (1 / 24)).astype(int)
        u, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
        cadk = np.median(np.diff(tt)) * 1440
        mb = np.bincount(inv, x) / cnt; ok = cnt >= 0.8 * 60 / cadk
        rms1h.append(1.4826 * np.median(np.abs(mb[ok] - np.median(mb[ok]))))
    out['rms1h_median_ppm'] = float(np.median(rms1h) * 1e6)
    out['n_points'] = int(len(t)); out['n_out_of_mask'] = int(o.sum())
    return out


if __name__ == '__main__':
    ds, ephname = sys.argv[1], sys.argv[2]
    methods = sys.argv[3].split(',') if len(sys.argv) > 3 else ['bw05', 'pw_bw03', 'gp']
    eph = get_eph(ephname)
    d = load_2min() if ds == '2min' else load_ffi()
    nraw = sum(len(v[0]) for v in d.values())
    cad = 2.0 if ds == '2min' else 10.0
    res = {}
    with Pool(min(3, len(methods))) as pool:
        outs = pool.starmap(detrend_dataset, [(d, m, eph) for m in methods])
    for m, (t, f, e, s, mk, gpp) in zip(methods, outs):
        st = resid_stats(t, f, e, s, mk, cad)
        st['n_raw'] = nraw; st['n_clipped'] = nraw - len(t)
        # transit-depth systematics check (box, white errors) at the mask ephemeris
        w = 1 / e ** 2
        dd, de, n = box_depth(t, f, w, eph[0], eph[1])
        st['box_depth_ppm'] = [dd * 1e6, de * 1e6, n]
        res[m] = st
        np.savez(f'{OUT}/lc_{ds}_{m}_{ephname}.npz', t=t, f=f, err=e, sector=s, masked=mk,
                 note=f'{ds} {m}; residual flux f = F/trend - 1; err = per-sector robust std of out-of-mask '
                      f'residuals (not beta-inflated); masked = inside transit/phase-0.5 mask (eph {ephname})')
        if gpp: save_json({str(k): list(v) for k, v in gpp.items()}, f'{OUT}/gp_params_{ds}_{ephname}.json')
        print(m, json.dumps(st), flush=True)
    save_json(res, f'{OUT}/detrend_stats_{ds}_{ephname}.json')
