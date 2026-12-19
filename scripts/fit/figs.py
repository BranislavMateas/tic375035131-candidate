"""Paper figures: fig_transit.pdf, fig_epochs.pdf, fig_corner.pdf.  usage: figs.py <method>"""
import sys
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from tmodel import GridLC, aR_from_rho, q_to_u
from oos import make_template

plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                     'legend.fontsize': 7, 'font.family': 'serif', 'mathtext.fontset': 'dejavuserif',
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'pdf.fonttype': 42, 'savefig.dpi': 300})
C_DATA = '#1f3b73'      # binned data
C_MOD = '#c0392b'       # model
C_OOS = '#d35400'       # later sectors
C_GREY = '0.55'


def binned(x, y, w, edges):
    i = np.digitize(x, edges) - 1; nb = len(edges) - 1
    ok = (i >= 0) & (i < nb)
    sw = np.bincount(i[ok], w[ok], nb); swy = np.bincount(i[ok], w[ok] * y[ok], nb)
    n = np.bincount(i[ok], minlength=nb)
    m = swy / np.where(sw > 0, sw, np.nan)
    # error from the scatter of points in the bin (accounts for the actual noise)
    sq = np.bincount(i[ok], w[ok] * (y[ok] - m[i[ok]]) ** 2, nb) / np.where(sw > 0, sw, np.nan)
    e = np.sqrt(sq / np.maximum(n - 1, 1))
    c = 0.5 * (edges[1:] + edges[:-1])
    return c, m, e, n


def model_curve(S, P, dt, expo):
    lc = GridLC(); aR = aR_from_rho(10 ** S['log10rho']['med'], P)
    inc = np.degrees(np.arccos(S['b']['med'] / aR)); u1, u2 = q_to_u(S['q1']['med'], S['q2']['med'])
    return lc.eval(dt, np.full(len(dt), float(expo)), P, S['k']['med'], aR, inc, u1, u2) - 1


if __name__ == '__main__':
    method = sys.argv[1] if len(sys.argv) > 1 else 'pw_bw03'
    fn_ng = f'{OUT}/fit_2min_{method}_all_null_ng.json'
    fit = json.load(open(fn_ng if os.path.exists(fn_ng) else f'{OUT}/fit_2min_{method}_all_null.json'))
    S = fit['posterior']; P, T0, f0 = S['P']['med'], S['T0']['med'], S['f0']['med']
    z = np.load(f'{OUT}/lc_2min_{method}_ffionly.npz')
    t, r, e, s = z['t'], z['f'], z['err'], z['sector']
    dt = phase_dt(t, P, T0); win = np.abs(dt) < 0.35
    x = dt[win] * 24; y = (r[win] - f0) * 1e6; w = 1 / e[win] ** 2
    xs = np.linspace(-8.4, 8.4, 3000)
    mod2 = model_curve(S, P, xs / 24, 2.0) * 1e6
    # ------------------------------------------------------------------ fig_transit
    zf = np.load(f'{OUT}/lc_ffi_{method}_ffionly.npz')
    tf, rf, ef, sf = zf['t'], zf['f'], zf['err'], zf['sector']
    ffik = json.load(open(f'{OUT}/fit_ffi_k_{method}.json'))
    f0f = ffik['S1-69']['posterior']['f0']['med']
    dtf = phase_dt(tf, P, T0); wf_ = np.abs(dtf) < 0.35
    xf = dtf[wf_] * 24; yf = (rf[wf_] - f0f) * 1e6; wf = 1 / ef[wf_] ** 2; sff = sf[wf_]
    mod10 = model_curve(S, P, xs / 24, 10.0) * 1e6; mod30 = model_curve(S, P, xs / 24, 30.0) * 1e6
    fig = plt.figure(figsize=(7.1, 3.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[3, 1.1], hspace=0.0, wspace=0.08, left=0.085, right=0.985, top=0.975,
                          bottom=0.125)
    XL = (-6.5, 6.5); YL = (-2600, 1300)
    ax = fig.add_subplot(gs[0, 0]); axr = fig.add_subplot(gs[1, 0], sharex=ax)
    sel = np.abs(x) < 6.6
    ax.plot(x[sel], y[sel], ',', color='0.8', alpha=0.25, rasterized=True, zorder=0)
    edges = np.arange(-6.5, 6.5001, 0.25)
    c, m, eb, n = binned(x, y, w, edges)
    ax.errorbar(c, m, eb, fmt='o', ms=2.6, color=C_DATA, ecolor=C_DATA, elinewidth=0.7, capsize=0, zorder=3,
                label='2-min data, 15-min bins')
    ax.plot(xs, mod2, color=C_MOD, lw=1.1, zorder=4, label='model (median, non-grazing fit)')
    ax.axhline(0, color='0.4', lw=0.5, ls=':')
    ax.set_ylim(*YL); ax.set_xlim(*XL); ax.set_ylabel('Relative flux [ppm]')
    ax.text(0.105, 0.925, 'SPOC 2-min PDCSAP, 41 sectors', transform=ax.transAxes, fontsize=7.5)
    ax.legend(loc='lower right', frameon=False, handlelength=1.5)
    plt.setp(ax.get_xticklabels(), visible=False)
    yb = (r[win] - f0) * 1e6 - model_curve(S, P, dt[win], 2.0) * 1e6
    c2, m2, e2, _ = binned(x, yb, w, edges)
    axr.errorbar(c2, m2, e2, fmt='o', ms=2.2, color=C_DATA, elinewidth=0.6, capsize=0)
    axr.axhline(0, color=C_MOD, lw=0.8); axr.set_ylim(-900, 900); axr.set_ylabel('Resid. [ppm]')
    axr.set_xlabel('Time from mid-transit [h]')
    # FFI
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax); axr2 = fig.add_subplot(gs[1, 1], sharex=ax2, sharey=axr)
    edges30 = np.arange(-6.5, 6.5001, 0.5)
    c, m, eb, n = binned(xf, yf, wf, edges30)
    sel = np.abs(xf) < 6.6
    ax2.plot(xf[sel], yf[sel], ',', color='0.8', alpha=0.35, rasterized=True, zorder=0)
    ax2.errorbar(c, m, eb, fmt='s', ms=2.4, color=C_DATA, elinewidth=0.7, capsize=0, zorder=3, label='FFI data, 30-min bins')
    ax2.plot(xs, mod10, color=C_MOD, lw=1.1, zorder=4, label='same model, 10-min exp.')
    ax2.plot(xs, mod30, color=C_MOD, lw=0.9, ls='--', zorder=4, label='same model, 30-min exp.')
    ax2.axhline(0, color='0.4', lw=0.5, ls=':')
    ax2.set_xlim(*XL)
    ax2.text(0.105, 0.925, 'TESS-SPOC FFI, S1–69', transform=ax2.transAxes, fontsize=7.5)
    ax2.legend(loc='lower right', frameon=False, handlelength=1.8)
    plt.setp(ax2.get_xticklabels(), visible=False); plt.setp(ax2.get_yticklabels(), visible=False)
    # FFI residuals vs. the exposure-matched model
    mf = np.where(sff <= 13, model_curve(S, P, xf / 24, 30.0), model_curve(S, P, xf / 24, 10.0)) * 1e6
    c3, m3, e3, _ = binned(xf, yf - mf, wf, edges30)
    axr2.errorbar(c3, m3, e3, fmt='s', ms=2.0, color=C_DATA, elinewidth=0.6, capsize=0)
    axr2.axhline(0, color=C_MOD, lw=0.8); plt.setp(axr2.get_yticklabels(), visible=False)
    axr2.set_xlabel('Time from mid-transit [h]')
    for a_, lab in ((ax, '(a)'), (ax2, '(b)')):
        a_.text(0.03, 0.92, lab, transform=a_.transAxes, fontsize=8.5, fontweight='bold')
    fig.savefig(f'{FIG}/fig_transit.pdf'); fig.savefig(f'{OUT}/fig_transit.png', dpi=200)
    plt.close(fig)
    # ------------------------------------------------------------------ fig_epochs
    # v2 nulls (lead author, after the interim review: no mask collisions)
    sg = json.load(open(f'{OUT}/signif_2min_{method}_ffionly_v2.json'))
    sgf = json.load(open(f'{OUT}/signif_ffi_{method}_ffionly_v2.json'))
    nz = np.load(f'{OUT}/null_2min_{method}_ffionly_v2.npz')
    nmask = nz['isnull']
    oos = json.load(open(f'{OUT}/oos_{method}_map.json')); oos_ng = json.load(open(f'{OUT}/oos_{method}_nongrazing.json'))
    groups = ['S1-13', 'S27-39', 'S62-69', 'S87-98']
    fig = plt.figure(figsize=(7.1, 2.55))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.25, 0.75], wspace=0.42, left=0.07, right=0.985, top=0.95,
                          bottom=0.17)
    ax = fig.add_subplot(gs[0])
    yrs = {}
    for g in groups:
        lo, hi = map(int, g[1:].split('-')); m = (s >= lo) & (s <= hi)
        tm = np.median(t[m]); yrs[g] = 2014 + (tm + 2457000 - 2456658.5) / 365.25   # BTJD -> decimal year
        v = sg['null'][g]
        col = C_OOS if g == 'S87-98' else C_DATA
        ax.errorbar(yrs[g], v['depth_ppm'], v['null_std_ppm'], fmt='o' if g != 'S87-98' else 'D', ms=4, color=col,
                    elinewidth=0.9, capsize=1.5, zorder=3)
        ax.text(yrs[g] + (0.12 if g != 'S87-98' else -0.15), v['depth_ppm'] + v['null_std_ppm'] + (190 if g == 'S1-13' else 70), g.replace('-', '–'), ha='center', fontsize=6.5, color=col)
        if g in sgf['null']:
            vf = sgf['null'][g]
            ax.errorbar(yrs[g] + 0.25, vf['depth_ppm'], vf['null_std_ppm'], fmt='s', ms=3.2, mfc='white', color=C_GREY,
                        elinewidth=0.7, capsize=1.2, zorder=2)
    va = sg['null']['all']
    ax.axhline(va['depth_ppm'], color=C_DATA, lw=0.8, ls='--')
    ax.axhspan(va['depth_ppm'] - va['null_std_ppm'], va['depth_ppm'] + va['null_std_ppm'], color=C_DATA, alpha=0.1, lw=0)
    ax.axhline(0, color='0.4', lw=0.5, ls=':')
    ax.set_xlim(2018.2, 2026.3); ax.set_ylim(-150, 2300)
    ax.set_xlabel('Year'); ax.set_ylabel('In-transit box depth [ppm]')
    from matplotlib.lines import Line2D
    hl = [Line2D([], [], marker='o', ls='', color=C_DATA, ms=4), Line2D([], [], marker='D', ls='', color=C_OOS, ms=4),
          Line2D([], [], marker='s', ls='', mfc='white', color=C_GREY, ms=3.2)]
    ax.legend(hl, ['2-min', '2-min, S87–98', 'FFI (overlapping transits)'], loc='lower left', bbox_to_anchor=(0, 0.075), frameon=False,
              fontsize=6.3, handletextpad=0.3, borderaxespad=0.2)
    ax.text(0.03, 0.93, '(a)', transform=ax.transAxes, fontsize=8.5, fontweight='bold')
    # (b) S87-98 folded at the fitted FFI ephemeris, predicted model (shape from 2-min S1-69, no free parameters)
    eph = json.load(open(f'{OUT}/eph_ffionly.json'))
    tg, m0, info = make_template(method, 'grazing')
    tg2, m02, info2 = make_template(method, 'nongrazing')
    ax = fig.add_subplot(gs[1])
    m = s >= 87
    dd = phase_dt(t[m], eph['P'], eph['T0']); ww = np.abs(dd) < 0.35
    xo = dd[ww] * 24; yo = r[m][ww] * 1e6; wo = 1 / e[m][ww] ** 2
    edges20 = np.arange(-6.5, 6.5001, 1 / 3)
    c, mm, eb, n = binned(xo, yo, wo, edges20)
    ax.errorbar(c, mm, eb, fmt='D', ms=2.6, color=C_OOS, elinewidth=0.7, capsize=0, label='S87–98, 20-min bins')
    ax.plot(tg * 24, m0 * 1e6, color=C_MOD, lw=1.1, label='prediction, S1–69 grazing')
    ax.plot(tg2 * 24, m02 * 1e6, color=C_MOD, lw=0.9, ls='--', label='prediction, S1–69 non-grazing')
    sp = oos['pred_sigma_min']
    ax.axvspan(-sp[1] / 60, sp[1] / 60, color=C_MOD, alpha=0.12, lw=0)
    ax.axhline(0, color='0.4', lw=0.5, ls=':')
    ax.set_xlim(-6.5, 6.5); ax.set_ylim(-3700, 1500)
    ax.set_xlabel('Time from predicted mid-transit [h]'); ax.set_ylabel('Relative flux [ppm]')
    ax.legend(loc='lower right', frameon=False, fontsize=6.3, handlelength=1.5)
    ax.text(0.03, 0.93, '(b)', transform=ax.transAxes, fontsize=8.5, fontweight='bold')
    # (c) odd / even / phase 0.5
    ax = fig.add_subplot(gs[2])
    labs, vals, errs, cols = [], [], [], []
    mn = sg['main']; nl = sg['null']
    for key, lab in (('all', 'all sectors'), ('all_odd', 'odd'), ('all_even', 'even'), ('all_ph05', r'$\phi=0.5$')):
        labs.append(lab); vals.append(mn[key][0] * 1e6)
        if key in ('all_odd', 'all_even'):
            errs.append(float(np.std(nz[key][nmask]) * 1e6))
        else:
            errs.append(mn[key][1] * 1e6 * nl['all']['null_std_over_white'])
        cols.append(C_DATA)
    for key, lab in (('S87-98', 'S87–98'), ('S87-98_odd', 'odd'), ('S87-98_even', 'even'), ('S87-98_ph05', r'$\phi=0.5$')):
        labs.append(lab); vals.append(mn[key][0] * 1e6)
        if key in ('S87-98_odd', 'S87-98_even'):
            errs.append(float(np.std(nz[key][nmask]) * 1e6))
        else:
            errs.append(mn[key][1] * 1e6 * nl['S87-98']['null_std_over_white'])
        cols.append(C_OOS)
    yy = np.arange(len(labs))[::-1].astype(float); yy[4:] -= 0.0; yy[:4] += 0.6
    for yi, v, er, cl in zip(yy, vals, errs, cols):
        ax.errorbar(v, yi, xerr=er, fmt='o', ms=3, color=cl, elinewidth=0.8, capsize=1.2)
    ax.set_yticks(yy); ax.set_yticklabels(labs, fontsize=6.8)
    ax.axvline(0, color='0.4', lw=0.5, ls=':')
    ax.axvline(va['depth_ppm'], color=C_DATA, lw=0.7, ls='--')
    ax.set_xlabel('Box depth [ppm]'); ax.set_xlim(-1200, 2300)
    ax.tick_params(axis='y', which='both', right=False, length=0)
    ax.text(0.04, 0.93, '(c)', transform=ax.transAxes, fontsize=8.5, fontweight='bold')
    fig.savefig(f'{FIG}/fig_epochs.pdf'); fig.savefig(f'{OUT}/fig_epochs.png', dpi=200)
    plt.close(fig)
    # ------------------------------------------------------------------ corner
    import corner
    fp = f'{OUT}/post_2min_{method}_all_null_ng.npz'   # conditional (b < 1 - k) posterior: the converged one
    pz = np.load(fp if os.path.exists(fp) else f'{OUT}/post_2min_{method}_all_null.npz')
    X = np.vstack([pz['k'], pz['b'], pz['rho'], pz['q1'], pz['q2']]).T
    # Drawn at its printed size, so that the labels stay legible in one column.
    plt.rcParams['lines.linewidth'] = 0.7
    fig = corner.corner(X, labels=[r'$R_p/R_\star$', r'$b$', r'$\rho_\star$ [g cm$^{-3}$]', r'$q_1$', r'$q_2$'],
                        quantiles=[0.16, 0.5, 0.84], show_titles=False, bins=40, smooth=1.0, max_n_ticks=3,
                        labelpad=0.22, label_kwargs=dict(fontsize=7.5), hist_kwargs=dict(lw=0.8),
                        contour_kwargs=dict(linewidths=0.6), data_kwargs=dict(ms=1.2), color=C_DATA,
                        range=[(np.percentile(X[:, 0], 0.2), np.percentile(X[:, 0], 99.8)), (0, 1.0),
                               (0, np.percentile(X[:, 2], 99.5)), (0, 1), (0, 0.4)])
    fig.set_size_inches(3.4, 3.4)
    fig.subplots_adjust(left=0.135, bottom=0.135, right=0.99, top=0.99)
    for a_ in fig.axes: a_.tick_params(labelsize=6)
    fig.savefig(f'{FIG}/fig_corner.pdf'); plt.close(fig)
    print('figures written')
