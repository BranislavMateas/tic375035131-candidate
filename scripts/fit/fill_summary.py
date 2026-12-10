"""Fill the PENDING_* blocks of SUMMARY.md from the final JSON outputs."""
import json, os, sys
import numpy as np
OUT = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/out/fit'
s = open(f'{OUT}/SUMMARY.md').read()


def fmt(v, nd):
    return f"{v['med']:.{nd}f} +{v['hi']:.{nd}f} / −{v['lo']:.{nd}f}"


if 'PENDING_NG_TABLE' in s and os.path.exists(f'{OUT}/fit_2min_pw_bw03_all_null_ng.json'):
    F = json.load(open(f'{OUT}/fit_2min_pw_bw03_all_null_ng.json')); S = F['posterior']; m = F['meta']
    rows = [('P [d]', fmt(S['P'], 7)), ('T0 [BTJD], reference epoch', fmt(S['T0'], 5)),
            (f"T0 propagated to epoch near BTJD 2291.52 [BTJD]", fmt(S['T0_2291'], 5)),
            ('k = Rp/R⋆', fmt(S['k'], 4)), ('b', fmt(S['b'], 2)), ('ρ⋆ [g cm⁻³] (circular)', fmt(S['rho'], 2)),
            ('a/R⋆', fmt(S['aR'], 2)), ('i [deg]', fmt(S['inc'], 2)), ('T14 [h]', fmt(S['T14_h'], 3)),
            ('T23 [h]', fmt(S['T23_h'], 3)), ('ingress/egress duration [min]', fmt(S['Tingress_min'], 1)),
            ('model depth at mid-transit [ppm]', fmt(S['depth_ppm'], 0)), ('k² [ppm]', fmt(S['k2_ppm'], 0)),
            ('q1', fmt(S['q1'], 2)), ('q2', fmt(S['q2'], 2)), ('u1', fmt(S['u1'], 2)), ('u2', fmt(S['u2'], 2)),
            ('jitter [ppm]', f"{S['jit']['med']*1e6:.0f} +{S['jit']['hi']*1e6:.0f} / −{S['jit']['lo']*1e6:.0f}"),
            ('flux offset f0 [ppm]', f"{S['f0']['med']*1e6:.0f} +{S['f0']['hi']*1e6:.0f} / −{S['f0']['lo']*1e6:.0f}")]
    tab = '| parameter | median +/− 68 % |\n|---|---|\n' + '\n'.join(f'| {a} | {b} |' for a, b in rows)
    tau = m['tau']
    tab += (f"\n\nConvergence: {m['nsteps']} steps × {m['nwalkers']} walkers, τ_max = {max(tau):.0f} "
            f"({m['steps_over_taumax']:.0f} τ_max; τ changed < 5 % between the last two checks: {m['tau_stable']}), "
            f"burn-in {m['burn']}, thin {m['thin']}, {m['nsamples']} samples; acceptance {m['acc']:.2f}; "
            f"corr(P, T0) = {S['corr_P_T0']:.2f}. 95 % intervals: k [{S['k']['p2_5']:.4f}, {S['k']['p97_5']:.4f}], "
            f"b [{S['b']['p2_5']:.2f}, {S['b']['p97_5']:.2f}], ρ⋆ [{S['rho']['p2_5']:.2f}, {S['rho']['p97_5']:.2f}] g cm⁻³.")
    s = s.replace('PENDING_NG_TABLE', tab)
    s = s.replace('| Transit fit (2-min, all) | PENDING_FIT_TABLE |',
                  f"| Transit fit, 2-min (non-grazing, b < 1−k) | P = {S['P']['med']:.7f} ± {max(S['P']['hi'], S['P']['lo']):.7f} d; "
                  f"T0 = {S['T0']['med']:.5f} ± {max(S['T0']['hi'], S['T0']['lo']):.5f} BTJD; k = {fmt(S['k'], 4)}; "
                  f"b = {fmt(S['b'], 2)}; ρ⋆ = {fmt(S['rho'], 2)} g cm⁻³; T14 = {fmt(S['T14_h'], 2)} h; "
                  f"depth = {fmt(S['depth_ppm'], 0)} ppm |")

if 'PENDING_FFI_SECTION' in s and os.path.exists(f'{OUT}/fit_ffi_k_pw_bw03.json'):
    K = json.load(open(f'{OUT}/fit_ffi_k_pw_bw03.json'))
    fx = K['fixed_geometry']
    lines = ["Geometry fixed at the medians of the 2-min conditional (non-grazing) fit: "
             f"P = {fx['P']:.7f}, T0 = {fx['T0']:.5f}, b = {fx['b']:.2f}, log10 ρ⋆ = {fx['log10rho']:.2f}, "
             f"q1 = {fx['q1']:.2f}, q2 = {fx['q2']:.2f}. Free: k, f0, jitter. TESS-SPOC FFI light curve detrended like the "
             "2-min data (FFI-only-ephemeris mask); model integrated over 30-min (S1–13) or 10-min (S27–69) exposures "
             "(exact boxcar on a 24-s grid, equivalent to supersampling); errors × per-season null factor "
             f"{', '.join(f'{a} {b:.2f}' for a, b in K['S1-69']['beta'].items())}.", '',
             '| FFI subset | k | model depth [ppm] | converged |', '|---|---|---|---|']
    for sub in ('S1-69', 'S1-13', 'S27-69'):
        p = K[sub]['posterior']
        lines.append(f"| {sub} | {fmt(p['k'], 4)} | {fmt(p['depth_ppm'], 0)} | {K[sub]['converged']} |")
    tk = K['twomin_k']
    lines += ['', f"2-min (all sectors, same geometry family): k = {fmt(tk, 4)}. The FFI and 2-min values agree "
              "(both fluxes are corrected for crowding by their pipelines; the FFI S1–69 and 2-min S1–69 data cover the same "
              "transits, so this is a check of pipeline/aperture dilution and detrending, not an independent detection)."]
    s = s.replace('PENDING_FFI_SECTION', '\n'.join(lines))

if 'PENDING_INJREC_SECTION' in s and os.path.exists(f'{OUT}/injrec_summary.json'):
    I = json.load(open(f'{OUT}/injrec_summary.json'))
    R = [json.loads(l) for l in open(f'{OUT}/injrec.jsonl')]
    rr = [r for r in R if r['i'] < 1000]
    bins = [(0.8, 1.5), (1.5, 2.2), (2.2, 3.0)]
    pb = [(1, 3), (3, 7), (7, 20)]
    tab = ['| Rp [R⊕] \\ P [d] | ' + ' | '.join(f'{a}–{b}' for a, b in pb) + ' |', '|---|---|---|---|']
    for lo, hi in bins:
        row = []
        for a, b in pb:
            sel = [r for r in rr if lo <= r['rp_re'] < hi and a <= r['P'] < b]
            row.append(f"{sum(r['recovered'] for r in sel)}/{len(sel)}" if sel else '–')
        tab.append(f'| {lo}–{hi} | ' + ' | '.join(row) + ' |')
    txt = [f"Original search code (`search_orig.py`, an unmodified copy of `$R/code/search.py`, function `run`) applied to "
           "the FFI light curve (S1–69) after removing the candidate's in-transit points (±1.5 T14), with batman transits "
           "injected (R⋆ = 0.43 R☉, M⋆ = 0.42 M☉ for a/R⋆ of the random set; quadratic LD u = 0.15, 0.49; integrated "
           "over the exposure). Recovered = a search peak with SDE ≥ 9 and |P_rec/P_inj − 1| < 0.01 (or at P/2, 2P).",
           '', f"Random set: P log-uniform 1–20 d, Rp uniform 0.8–3 R⊕, b uniform 0–0.9, random phase: "
           f"**{I['frac_random']*100:.0f} % recovered ({sum(r['recovered'] for r in rr)}/{I['n_random']})**.", '', *tab, '',
           f"Candidate-like set (P = 3.962056 d, k and a/R⋆ from the 2-min non-grazing fit, i.e. Rp = {I['candlike_rp_re']:.2f} R⊕ for "
           f"R⋆ = 0.43 R☉, k² = {I['candlike_depth_ppm']:.0f} ppm, same duration as observed; random phase 0.15–0.85): "
           f"**{I['frac_candlike']*100:.0f} % recovered ({int(round(I['frac_candlike']*I['n_candlike']))}/{I['n_candlike']})**.",
           "Small numbers (binomial uncertainties are large); the search's own per-star detrending and SDE threshold were used unchanged."]
    s = s.replace('PENDING_INJREC_SECTION', '\n'.join(txt))

open(f'{OUT}/SUMMARY.md', 'w').write(s)
print('remaining placeholders:', [x for x in ('PENDING_NG_TABLE', 'PENDING_FIT_TABLE', 'PENDING_FFI_SECTION', 'PENDING_INJREC_SECTION') if x in s])
