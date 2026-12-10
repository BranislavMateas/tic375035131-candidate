"""Figure: Gaia DR3 colour-magnitude diagram (fig_cmd.pdf)."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '.'); from bhac15 import read_iso
OUT = sys.argv[1]; FIG = sys.argv[2]
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'axes.linewidth': 0.6,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
bg = pd.read_csv(f'{OUT}/raw/gaia_100pc_random10pct.csv.gz'); bg['MG'] = bg.phot_g_mean_mag + 5*np.log10(bg.parallax/100)
g = pd.read_csv(f'{OUT}/raw/gaia_target.csv').iloc[0]
MG = g.phot_g_mean_mag + 5*np.log10(g.parallax/100); col = g.bp_rp
# EEM sequence
cols = None; rows = []
for line in open(f'{OUT}/raw/dl/EEM_dwarf_UBVIJHK_colors_Teff.txt'):
    if line.startswith('#SpT') and cols is None: cols = line[1:].split(); continue
    if cols and line[:1] in 'OBAFGKMLTY':
        rows.append(line.split()[:len(cols)])
    if cols and line.startswith('#') and rows: break
e = pd.DataFrame(rows, columns=cols).replace({'...': np.nan, '.....': np.nan, '....': np.nan})
for c in ['Bp-Rp', 'M_G']: e[c] = pd.to_numeric(e[c], errors='coerce')
e = e.dropna(subset=['Bp-Rp', 'M_G']).sort_values('Bp-Rp')
iso, _ = read_iso()
fig, ax = plt.subplots(figsize=(3.4, 3.5))
ax.hexbin(bg.bp_rp, bg.MG, gridsize=(140, 110), extent=(0.5, 4.5, 3, 16), bins='log', cmap='Greys', mincnt=1, linewidths=0, zorder=0)
ax.plot(e['Bp-Rp'], e.M_G, color='k', lw=1.0, zorder=3, label='Dwarf sequence (Pecaut & Mamajek 2013)')
ax.plot(e['Bp-Rp'], e.M_G - 0.753, color='k', lw=0.9, ls='--', zorder=3, label='Equal-mass binaries ($-$0.753 mag)')
blues = ['#9ecae1', '#4292c6', '#2171b5', '#08306b']
for a, c in zip([0.01, 0.02, 0.04, 1.0], blues):
    d = iso[a]; k = (d['M/Ms'] >= 0.08) & (d['M/Ms'] <= 1.0)
    lab = f'{a*1e3:.0f} Myr' if a < 0.5 else '1 Gyr'
    ax.plot((d['G_BP']-d['G_RP'])[k], d['G'][k], color=c, lw=1.0, zorder=2)
    # direct label at the right end of each isochrone inside the plot window
    x = (d['G_BP']-d['G_RP'])[k]; y = d['G'][k]
    if a < 0.5:
        j = np.argmax(np.where(x < 4.1, x, -1)); ax.text(x[j]+0.04, y[j], lab, color=c, fontsize=6.5, ha='left', va='center', zorder=4)
    else:
        ax.text(2.3, 10.95, lab, color=c, fontsize=6.5, ha='left', va='top', zorder=4)
ax.errorbar(col, MG, xerr=0.02, yerr=0.004, fmt='*', ms=11, mfc='#d62728', mec='k', mew=0.6, ecolor='k', elinewidth=0.6, zorder=5,
            label='TIC 375035131')
ax.text(0.03, 0.03, 'Blue: BHAC15 isochrones', transform=ax.transAxes, ha='left', va='bottom', fontsize=6.5, color='#2171b5')
ax.set_xlim(1.0, 4.2); ax.set_ylim(14.5, 4.0)
ax.set_xlabel(r'$G_{\rm BP}-G_{\rm RP}$ (mag)'); ax.set_ylabel(r'$M_G$ (mag)')
ax.legend(loc='upper right', fontsize=6.2, frameon=False, handlelength=2.2)
fig.tight_layout(pad=0.3)
fig.savefig(f'{FIG}/fig_cmd.pdf'); fig.savefig(f'{OUT}/fig_cmd_preview.png', dpi=200)
print('saved')
