"""Print the key numbers from all result JSONs (for writing SUMMARY.md)."""
import sys, json, os
sys.path.insert(0, '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit')
from common import OUT


def J(fn):
    p = f'{OUT}/{fn}'
    return json.load(open(p)) if os.path.exists(p) else None


ds = J('detrend_stats_2min_ffionly.json')
if ds:
    print('### detrending (2-min, FFI-only-ephemeris mask)')
    for m, v in ds.items():
        print(f"{m:8s} sigma_pt {v['sigma_point_median_ppm']:.0f} p2p {v['p2p_median_ppm']:.0f} rms1h {v['rms1h_median_ppm']:.0f} "
              f"beta(1-2h) {v['beta_1to2h']:.2f} ratios {[(k, round(x[0], 2), round(x[1], 2)) for k, x in v['beta_ratios'].items()]} "
              f"other {[(k, round(x[0], 2)) for k, x in v['beta_other'].items()]} box {v['box_depth_ppm'][0]:.0f}+-{v['box_depth_ppm'][1]:.0f} clipped {v['n_clipped']}/{v['n_raw']}")
for ds_, m in (('2min', 'pw_bw03'), ('2min', 'bw05'), ('2min', 'gp'), ('ffi', 'pw_bw03')):
    s = J(f'signif_{ds_}_{m}_ffionly.json')
    if not s: continue
    print(f'### signif {ds_} {m}')
    for k, v in s['null'].items():
        line = (f"{k:7s} d={v['depth_ppm']:.0f}+-{v['white_err_ppm']:.0f}w ({v['snr_white']:.1f}w) nullstd={v['null_std_ppm']:.0f} "
                f"({v['null_std_over_white']:.2f}x) nullmean={v['null_mean_ppm']:.0f} sig_emp={v['sigma_emp']:.2f} "
                f"(no-mean-sub {v['sigma_emp_nomeansub']:.2f}) maxnull={v['null_max_ppm']:.0f} p={v['p_value']:.4f} n={v['null_n']} "
                f"scanmax={v['scan_max_depth_ppm']:.0f}@{v['scan_max_phase']:.3f} ({v['scan_max_sigma_emp']:.2f}s)")
        if 'odd_minus_even_ppm' in v:
            line += f" | odd-even={v['odd_minus_even_ppm']:.0f} nullstd={v['odd_even_null_std_ppm']:.0f} ({v['odd_even_sigma_emp']:.2f}s, p={v['odd_even_p_abs']:.3f})"
        if 'scan_045_055_max_ppm' in v:
            line += f" | max(0.45-0.55)={v['scan_045_055_max_ppm']:.0f}@{v['scan_045_055_max_phase']:.3f}"
        print(line)
    mn = s['main']
    for k in ('all', 'S87-98', 'S1-69'):
        if k + '_odd' in mn:
            print(f"  {k}: odd {mn[k+'_odd'][0]*1e6:.0f}+-{mn[k+'_odd'][1]*1e6:.0f}w even {mn[k+'_even'][0]*1e6:.0f}+-{mn[k+'_even'][1]*1e6:.0f}w "
                  f"ph0.5 {mn[k+'_ph05'][0]*1e6:.0f}+-{mn[k+'_ph05'][1]*1e6:.0f}w ntr {mn[k+'_ntransits'][0]}")
e = J('eph_ffionly.json')
if e:
    print('### FFI-only ephemeris'); print(json.dumps({k: v for k, v in e.items() if k != 'posterior'}, default=float))
    print({k: (round(v['med'], 6), round(v['lo'], 6), round(v['hi'], 6)) for k, v in e['posterior'].items()})
for tag in ('2min_pw_bw03_all_null', '2min_pw_bw03_S1-69_null', '2min_pw_bw03_all_out'):
    f = J(f'fit_{tag}.json')
    if not f: continue
    print(f'### fit {tag}'); print(json.dumps(f['meta']))
    for k, v in f['posterior'].items():
        if isinstance(v, dict): print(f"  {k:12s} {v['med']:.7g} +{v['hi']:.3g} -{v['lo']:.3g} [{v['p2_5']:.5g}, {v['p97_5']:.5g}]")
        else: print(f'  {k} {v}')
o = J('oos_pw_bw03.json')
if o: print('### OOS'); print(json.dumps(o, indent=0, default=float))
k = J('fit_ffi_k_pw_bw03.json')
if k:
    print('### FFI k')
    for sub in ('S1-69', 'S1-13', 'S27-69'):
        p = k[sub]['posterior']
        print(sub, {x: (round(p[x]['med'], 5), round(p[x]['lo'], 5), round(p[x]['hi'], 5)) for x in p}, k[sub]['beta'], k[sub]['converged'])
i = J('injrec_summary.json')
if i: print('### injrec', i)
