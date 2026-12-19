#!/usr/bin/env python3
"""Did a neighbour of TIC 375035131 fade in Gaia during a predicted transit?

Offline. Usage: python scripts/external/gaia_neighbours.py [--figure out.pdf] > data/external/gaia_neighbours.json
Inputs: dr4_epoch_photometry.csv (Gaia DR4 epoch photometry) and aperture_shares.csv
(share of the aperture flux from the PRF scene model, SPOC CROWDSAP and FLFRCSAP per sector).

Required fade of a neighbour n. In sector s the crowding-corrected dip is eps * F_n,ap / F_target,ap,
so a flat eclipse needs eps = D / mean_s(F_n,ap / F_target,ap):
  prf        F_n,ap / F_target,ap = share_s / CROWDSAP_s
  all_light  all light of n in the aperture: F_n / (F_target * FLFRCSAP_s), a lower bound without a PRF for n
D is the mean TESS deficit in a 1.82-h box over all transits. A V-shaped eclipse, or one that occurs in
only one parity, must therefore be deeper at its centre to give the same D.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

DATA = Path(__file__).resolve().parents[2] / 'data/external'
P, T0, T14_H = 3.9620626, 2459560.94480, 2.32      # Table 4 of the paper, BJD_TDB
DEPTH, DEPTH_ERR = 1091e-6, 125e-6
BOX_H = 0.8 * 2.27                                  # width of the TESS depth box
TIMING_ERR_MIN = 8.94, 7.76                         # 1-sigma errors of the two mid-transits (posterior of Table 4)
SHAPES = {'flat': None, 'v': T14_H, 'v_long': 3.67}  # total duration of the V shapes in hours
TARGET, NEIGHBOURS = '375035131', ('375035134', '375035130', '375035137')
ROTATION, TESS_RANGE, N_PERM = (0.5, 2.0), (0.9269, 0.9293), 4999


def tdb(offset):
    """Gaia epoch times are barycentric JD(TCB) - 2455197.5."""
    return Time(2455197.5, offset, format='jd', scale='tcb').tdb.jd


def series(rows, tic, band):
    sel = [r for r in rows if r['tic'] == tic and r[f'{band}_flux'] and float(r[f'{band}_flux']) > 0]
    t = tdb(np.array([float(r[f'{band}_obs_time']) for r in sel]))
    cycle = np.round((t - T0) / P).astype(int)
    hours = (t - T0 - cycle * P) * 24
    flux = np.array([float(r[f'{band}_flux']) for r in sel])
    out = np.abs(hours) > 2.0
    rel = flux / np.median(flux[out]) - 1
    return dict(t=t, cycle=cycle, hours=hours, rel=rel, out=out, inside=np.abs(hours) < T14_H / 2,
                flag=np.array([int(r['transit_proc_flags']) for r in sel]))


def required(shares, tic):
    tmag = {r['tic']: float(r['tmag_tic']) for r in shares}
    ratio = 10 ** (-0.4 * (tmag[tic] - tmag[TARGET]))
    mine = [r for r in shares if r['tic'] == tic]
    prf = np.mean([float(r['prf_share']) / float(r['crowdsap']) for r in mine])
    full = np.mean([ratio / float(r['flfrcsap']) for r in mine])
    return {'prf': DEPTH / prf, 'all_light': DEPTH / full}


def relative_fade(hours, shape, one_parity):
    """Fade at a given time in units of the flat-eclipse depth, for the same mean TESS deficit."""
    total = SHAPES[shape]
    if total is None:
        here, mean = np.ones(np.shape(hours)), 1.0
    else:
        here = np.clip(1 - np.abs(hours) / (total / 2), 0, None)
        mean = 1 - (BOX_H / 4) / (total / 2)        # average of the V over the box
    return here / mean * (2 if one_parity else 1)


def rejection(rel, fade, sd):
    """Sigma by which the mean flux lies above the expected fades (shared TESS depth error included)."""
    expected = np.mean(fade)
    return float((np.mean(rel) + expected) / np.hypot(sd / len(rel) ** 0.5, expected * DEPTH_ERR / DEPTH))


def periodogram(t, y):
    """Highest least-squares sinusoid power, with a permutation test over the same grid."""
    f = np.linspace(1 / ROTATION[1], 1 / ROTATION[0], int(12 * np.ptp(t) * (1 / ROTATION[0] - 1 / ROTATION[1])))
    a = 2 * np.pi * f[:, None] * (t - t.mean())
    s, c = np.sin(a), np.cos(a)
    s -= s.mean(1, keepdims=True)
    c -= c.mean(1, keepdims=True)
    s /= np.linalg.norm(s, axis=1, keepdims=True)
    c -= (s * c).sum(1, keepdims=True) * s
    c /= np.linalg.norm(c, axis=1, keepdims=True)
    z = (y - y.mean()) / np.linalg.norm(y - y.mean())
    power = (s @ z) ** 2 + (c @ z) ** 2
    near = (1 / f >= TESS_RANGE[0]) & (1 / f <= TESS_RANGE[1])
    rng = np.random.default_rng(375035131)
    top = top_near = 0
    for _ in range(0, N_PERM + 1, 100):
        m = np.array([rng.permutation(z) for _ in range(100)]).T
        q = (s @ m) ** 2 + (c @ m) ** 2
        top += int((q.max(0) >= power.max()).sum())
        top_near += int((q[near].max(0) >= power[near].max()).sum())
    n = (N_PERM + 1)
    return {'n_epochs': len(t), 'peak_period_d': round(float(1 / f[power.argmax()]), 5),
            'p_peak_0.5_to_2_d': (top + 1) / (n + 1), 'p_tess_range': (top_near + 1) / (n + 1)}


def first_per_visit(t, gap=0.25):
    keep, last = [], -np.inf
    for i in np.argsort(t):
        if t[i] > last + gap:
            keep.append(i)
            last = t[i]
    return np.array(keep)


def analyse():
    rows = list(csv.DictReader((DATA / 'dr4_epoch_photometry.csv').open()))
    shares = list(csv.DictReader((DATA / 'aperture_shares.csv').open()))
    out = {'ephemeris': {'P_d': P, 'T0_bjd_tdb': T0, 'T14_h': T14_H}, 'neighbours': {}, 'target': {}, 'rotation': {}}
    for tic in NEIGHBOURS:
        g = series(rows, tic, 'g')
        rel, hours = g['rel'][g['inside']], g['hours'][g['inside']]
        ctrl = g['rel'][g['out']]
        sd, mad = ctrl.std(ddof=1), 1.4826 * np.median(abs(ctrl - np.median(ctrl)))
        need = required(shares, tic)
        res = {'required_fade_pct': {k: round(100 * v, 3) for k, v in need.items()},
               'n_control': len(ctrl), 'control_sd_pct': round(100 * sd, 3), 'control_mad_pct': round(100 * mad, 3),
               'events': [{'cycle': int(c), 'minutes_from_mid': round(60 * h, 1), 'g_change_pct': round(100 * r, 3), 'proc_flags': int(f)}
                          for c, h, r, f in zip(g['cycle'][g['inside']], hours, rel, g['flag'][g['inside']])],
               'controls_at_least_that_faint': {k: int((ctrl <= -v).sum()) for k, v in need.items()}, 'sigma': {}}
        for kind, eps in need.items():
            for shape in SHAPES:
                both = eps * relative_fade(hours, shape, False)
                one = eps * relative_fade(hours, shape, True)
                res['sigma'][f'{kind}_{shape}'] = {
                    'every_event': round(rejection(rel, both, sd), 1),
                    'one_parity_weaker': round(min(rejection(rel[[i]], one[[i]], sd) for i in range(len(rel))), 1)}
            early = eps * relative_fade(hours + np.array(TIMING_ERR_MIN) / 60, 'v', False)
            res['sigma'][f'{kind}_v_if_transits_1sigma_early'] = round(rejection(rel, early, sd), 1)
            res['sigma'][f'{kind}_flat_each_event_alone'] = [round(rejection(rel[[i]], np.full(1, eps), sd), 1) for i in range(len(rel))]
            res['sigma'][f'{kind}_flat_robust_scatter'] = round(rejection(rel, np.full(len(rel), eps), mad), 1)
            res['sigma'][f'{kind}_flat_half_depth_in_g'] = round(rejection(rel, np.full(len(rel), eps / 2), sd), 1)
        out['neighbours'][tic] = res
    for band in ('g', 'bp', 'rp'):
        s = series(rows, TARGET, band)
        good = s['out'] & (s['rel'] < 0.1)
        out['target'][band] = {'control_sd_pct': round(100 * s['rel'][good].std(ddof=1), 2),
                               'events': [{'cycle': int(c), 'change_pct': round(100 * r, 2)}
                                          for c, r in zip(s['cycle'][s['inside']], s['rel'][s['inside']])]}
        if band == 'bp':
            low = s['rel'][s['inside']].min()
            out['target'][band]['controls_at_least_that_faint'] = [int((s['rel'][good] <= low).sum()), int(good.sum())]
    for tic in (TARGET, '375035134', '375035130', '737169485'):
        s = series(rows, tic, 'g')
        ok = abs(s['rel']) < 5 * 1.4826 * np.median(abs(s['rel'])) if tic == TARGET else np.ones(len(s['t']), bool)
        t, y = s['t'][ok], s['rel'][ok]
        v = first_per_visit(t)
        out['rotation'][tic] = {'all': periodogram(t, y), 'one_per_visit': periodogram(t[v], y[v])}
    return out, rows


def figure(out, rows, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                         'legend.fontsize': 7, 'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'axes.linewidth': 0.6,
                         'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'ytick.direction': 'in', 'pdf.fonttype': 42})
    fig, axes = plt.subplots(3, 1, figsize=(3.4, 4.6), sharex=True, gridspec_kw={'hspace': 0.1})
    limits = {'375035134': (-3.4, 2.6, [-3, -2, -1, 0, 1, 2]), '375035130': (-11.5, 3.5, [-10, -5, 0]),
              '375035137': (-0.68, 0.22, [-0.6, -0.4, -0.2, 0, 0.2])}
    rng = np.random.default_rng(1)
    for ax, tic in zip(axes, NEIGHBOURS):
        g, r = series(rows, tic, 'g'), out['neighbours'][tic]
        y = 100 * g['rel'][g['out']]
        lo, hi, ticks = limits[tic]
        ax.axhline(0, color='0.75', lw=0.6, zorder=0)
        ax.plot(rng.uniform(0, 5, len(y)), y, '.', color='0.6', ms=3.2, label='epochs outside transit')
        e = [v['g_change_pct'] for v in r['events']]
        ax.errorbar([6.3, 8.4], e, r['control_sd_pct'], fmt='o', ms=4, lw=1, color='#1f3b73', label='predicted transits')
        ax.plot([5.4, 9.3], [-r['required_fade_pct']['prf']] * 2, color='#c0392b', lw=1.5, label='fade needed (PRF model)')
        if r['required_fade_pct']['all_light'] > 0.1:
            ax.plot([5.4, 9.3], [-r['required_fade_pct']['all_light']] * 2, color='#c0392b', lw=1.2, ls=':', label='minimum, no PRF model')
        ax.set(ylim=(lo, hi), yticks=ticks, xlim=(-0.4, 9.7))
        ax.text(0.02, 0.06, f'TIC {tic}', transform=ax.transAxes)
        hidden = int((y < lo).sum() + (y > hi).sum())
        if hidden:
            ax.text(0.55, 0.06, f'{hidden} off scale', transform=ax.transAxes, ha='right', fontsize=6.5, color='0.4')
    axes[0].legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, columnspacing=1.2, handlelength=1.6)
    axes[1].set_ylabel('Gaia $G$ flux change [%]')
    axes[2].set_xticks([2.5, 6.3, 8.4], ['2014–2019', 'Mar 2016', 'Mar 2017'])
    axes[2].tick_params(axis='x', length=0)
    fig.savefig(path, bbox_inches='tight', metadata={'CreationDate': None})


if __name__ == '__main__':
    result, table = analyse()
    if '--figure' in sys.argv:
        figure(result, table, sys.argv[sys.argv.index('--figure') + 1])
    print(json.dumps(result, indent=1))
