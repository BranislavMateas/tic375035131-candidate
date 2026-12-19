"""Figure: rotation of TIC 375035131 (fig_rotation.pdf). (a) Lomb-Scargle periodograms of all 41 SPOC 2-min sectors
(grey), one representative sector highlighted; (b) that sector phase-folded on P_rot (flares removed), binned;
(c) per-sector P_rot and (d) per-sector half peak-to-peak amplitude vs time."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = sys.argv[1]; FIG = sys.argv[2]; REP = int(sys.argv[3]) if len(sys.argv) > 3 else 30
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True})
st = np.load(f'{OUT}/raw/rot_store.npy', allow_pickle=True).item()
df = pd.read_csv(f'{OUT}/rotation_per_sector.csv')
fig = plt.figure(figsize=(3.4, 5.6))
gs0 = fig.add_gridspec(3, 1, height_ratios=[1.25, 1.25, 1.5], hspace=0.42)
gsb = gs0[2].subgridspec(2, 1, hspace=0.08)
ax = fig.add_subplot(gs0[0])
for s, d in st.items():
    ax.plot(1/d['freq'], d['power'], color='0.6', lw=0.35, alpha=0.6, zorder=1)
d = st[REP]; ax.plot(1/d['freq'], d['power'], color='#08519c', lw=0.8, zorder=2, label=f'Sector {REP}')
ax.set_xscale('log'); ax.set_xlim(0.1, 12); ax.set_ylim(0, None)
ax.set_xlabel('Period (d)'); ax.set_ylabel('LS power')
ax.axvline(0.928, color='k', ls=':', lw=0.6, zorder=0)
ax.text(0.95, 0.92, f'All 41 sectors (grey)\nSector {REP} (blue)', transform=ax.transAxes, ha='right', va='top', fontsize=6.5)
ax.text(0.02, 0.92, '(a)', transform=ax.transAxes, fontsize=8, va='top')
# (b) folded
ax2 = fig.add_subplot(gs0[1]); r = df[df.sector == REP].iloc[0]; P = r.P_fit
t, f, fm = d['t'], d['f'], d['fmask']; k = ~fm
ph = ((t[k] - t[k].min())/P) % 1
ax2.plot(ph, (f[k]-1)*100, '.', ms=1.2, mew=0, color='0.7', rasterized=True)
bins = np.linspace(0, 1, 51); idx = np.digitize(ph, bins) - 1
mb = np.array([np.median(f[k][idx == i]) for i in range(50)]); eb = np.array([1.2533*np.std(f[k][idx == i])/np.sqrt((idx == i).sum()) for i in range(50)])
ax2.errorbar(0.5*(bins[1:]+bins[:-1]), (mb-1)*100, yerr=eb*100, fmt='o', ms=2.5, color='#08519c', elinewidth=0.6, capsize=0)
ax2.set_ylim(-3.5, 3.5); ax2.set_xlim(0, 1)
ax2.set_xlabel(f'Phase (P = {P:.4f} d)'); ax2.set_ylabel('Rel. flux (%)')
ax2.text(0.02, 0.92, f'(b) Sector {REP}, flares removed', transform=ax2.transAxes, fontsize=7, va='top')
# (c) P_rot vs time ; (d) amplitude vs time
yr = 2000 + (df.t_mid + 2457000 - 2451544.5)/365.25
ax3 = fig.add_subplot(gsb[0])
hf = df.half_flag.astype(bool)
ax3.errorbar(yr[~hf], df.P_fit[~hf], yerr=df.sigP_hwhm[~hf], fmt='o', ms=2.5, color='k', elinewidth=0.5, capsize=0)
ax3.errorbar(yr[hf], df.P_fit[hf], yerr=2*df.sigP_hwhm[hf], fmt='o', ms=2.5, mfc='w', mec='k', color='k', elinewidth=0.5, capsize=0)
ax3.set_ylabel(r'$P_{\rm rot}$ (d)'); ax3.set_ylim(0.90, 0.955); ax3.tick_params(labelbottom=False)
ax3.text(0.98, 0.88, '(c)', transform=ax3.transAxes, fontsize=8, va='top', ha='right')
ax4 = fig.add_subplot(gsb[1], sharex=ax3)
ax4.plot(yr, df.half_ptp_model*100, 'o', ms=2.5, color='k')
ax4.set_ylabel('Amp. (%)'); ax4.set_xlabel('Year'); ax4.set_ylim(0, 1.7)
ax4.text(0.98, 0.88, '(d)', transform=ax4.transAxes, fontsize=8, va='top', ha='right')
fig.subplots_adjust(left=0.17, right=0.97, top=0.985, bottom=0.07)
fig.savefig(f'{FIG}/fig_rotation.pdf', dpi=300); fig.savefig(f'{OUT}/fig_rotation_preview.png', dpi=200)
print('saved')
