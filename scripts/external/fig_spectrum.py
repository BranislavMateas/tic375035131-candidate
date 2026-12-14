"""Figure: SDSS spectrum of TIC 375035131 and its Na I strength among other M4 dwarfs.

python scripts/external/fig_spectrum.py OUTPUT.pdf      uses the files in data/external only
"""
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from check import column, read, robust
from sdss_lines import LINES

FIELD, YOUNG, GROUPS, STAR = "0.62", "#e08a00", "#2171b5", "#d62728"
plt.rcParams.update({"font.size": 7.5, "font.family": "serif", "mathtext.fontset": "dejavuserif", "axes.linewidth": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
fig = plt.figure(figsize=(3.4, 3.35))
grid = fig.add_gridspec(2, 1, height_ratios=(1, 1.7), hspace=0.58, left=0.13, right=0.985, top=0.945, bottom=0.105)
top = grid[0].subgridspec(1, 3, wspace=0.33)

table = read("sdss_375035131")
wave = column(table, "rest_vacuum_A")
for k, (name, label, low, high, ticks, limits) in enumerate((
        ("ha", r"H$\alpha$", 6546, 6584, (6550, 6575), (0.75, 2.75)),
        ("li", r"Li$\,$I", 6695, 6719, (6700, 6715), (0.72, 1.18)),
        ("na", r"Na$\,$I", 8171, 8210, (8175, 8200), (0.42, 1.12)))):
    ax = fig.add_subplot(top[k])
    for key, colour, width in (("field_median", FIELD, 2.2), ("lcc_median", YOUNG, 1.2), ("flux", STAR, 1.0)):
        flux = column(table, key)
        parts = [(wave > a) & (wave < b) & np.isfinite(flux) for a, b in LINES[name][1]]
        level = np.interp(wave, [wave[p].mean() for p in parts], [np.median(flux[p]) for p in parts])
        ax.plot(wave, flux / level, color=colour, lw=width, solid_joinstyle="round")
    ax.set(xlim=(low, high), ylim=limits, xticks=ticks)
    ax.set_title(label, fontsize=7.5, pad=2.5)
    ax.tick_params(labelsize=6.2, pad=2)
    if not k:
        ax.set_ylabel("Relative flux", labelpad=2)
    elif k == 1:
        ax.set_xlabel("Rest vacuum wavelength (Å)", fontsize=7.0, labelpad=2)

rows = [r for r in read("sdss_lines") if all(r[k] for k in LINES)]
kind = np.array([r["sample"] for r in rows])
colour, height, na, error = (column(rows, k) for k in ("bp_rp", "height_mag", "na", "na_err"))
field = use = kind == "field"
for _ in range(6):
    rest = na - np.polyval(np.polyfit(colour[use], na[use], 1), colour)
    use = field & (abs(rest) < 3 * robust(rest[field]))
own = kind == "target"
near = abs(colour - colour[own]) < 0.1
ax = fig.add_subplot(grid[1])
ax.axhline(0, color="0.8", lw=0.6, zorder=0)
ax.axvline(0.753, color="0.45", lw=0.7, ls="--", zorder=0)
ax.text(0.70, -2.05, "Equal-mass\nbinaries", ha="right", va="center", fontsize=6.5, color="0.3")
for names, c, marker, size, text in (
        (("field", "field_high"), FIELD, "o", 3, "Field"), (("LCC", "UCL"), YOUNG, "o", 11, "Sco–Cen"),
        (("30-60",), GROUPS, "s", 11, "30–60 Myr groups")):
    k = near & np.isin(kind, names)
    ax.scatter(height[k], rest[k], s=size, c=c, marker=marker, linewidths=0.3, edgecolors="w" if size > 3 else "none",
               label=text, zorder=1 if size == 3 else 2)
ax.errorbar(height[own], rest[own], error[own], fmt="*", ms=11, mfc=STAR, mec="k", mew=0.6, ecolor="k", elinewidth=0.8,
            zorder=4, label="TIC 375035131")
ax.set(xlim=(-1.1, 2.6), ylim=(-2.55, 1.7), xlabel="Height above the dwarf sequence (mag)",
       ylabel=r"Na$\,$I $-$ field trend (Å)")
ax.yaxis.labelpad = 2
fig.legend(*ax.get_legend_handles_labels(), loc="center", bbox_to_anchor=(0.545, 0.562), ncol=4, fontsize=6.1, frameon=False,
           handletextpad=0.4, handlelength=1, columnspacing=1, markerscale=0.7)
fig.savefig(sys.argv[1], metadata={"CreationDate": None})
