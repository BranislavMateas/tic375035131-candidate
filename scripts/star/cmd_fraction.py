"""Fraction of Gaia DR3 stars within 100 pc that lie as high above the dwarf sequence as TIC 375035131.

Uses every DR3 star in the colour interval, not the random 10% drawn in Figure 1, and excludes the target.
The sequence is the Mamajek dwarf table (Pecaut & Mamajek 2013, online version 2022.04.16), linear in BP-RP.
usage: cmd_fraction.py <output.json>
"""
import csv
import io
import json
import sys
import urllib.parse
import urllib.request

import numpy as np

TARGET, HALF = '5477414712199334016', 0.05
EEM = 'https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt'
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
ADQL = ('SELECT source_id, parallax, phot_g_mean_mag, bp_rp, random_index FROM gaiadr3.gaia_source '
        'WHERE parallax > 10 AND parallax_over_error > 10 AND ruwe < 1.4 AND bp_rp BETWEEN 2.854 AND 2.956')

lines = urllib.request.urlopen(EEM, timeout=60).read().decode().splitlines()
start = next(i for i, l in enumerate(lines) if l.startswith('#SpT'))
cols = lines[start].split(); ic, im = cols.index('Bp-Rp'), cols.index('M_G')
seq = []
for l in lines[start + 1:]:
    if l.startswith('#'): break
    v = l.split()
    if v[0][0] in 'KM' and '...' not in v[ic] + v[im]: seq.append((float(v[ic]), float(v[im])))
colour, mag = np.array(sorted(seq)).T

body = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=ADQL)).encode()
rows = list(csv.DictReader(io.StringIO(urllib.request.urlopen(TAP, body, timeout=300).read().decode())))
ids = np.array([r['source_id'] for r in rows])
plx, g, c, ri = (np.array([float(r[k]) for r in rows]) for k in ('parallax', 'phot_g_mean_mag', 'bp_rp', 'random_index'))
height = np.interp(c, colour, mag) - (g + 5 * np.log10(plx / 100))
tgt = ids == TARGET
sel = (np.abs(c - c[tgt][0]) < HALF) & ~tgt
res = dict(adql=ADQL, target_bp_rp=c[tgt][0], target_height_mag=height[tgt][0], half_width_mag=HALF)
for name, m in (('all', sel), ('random_10pct', sel & (ri < 180000000))):
    k, n = int((height[m] >= height[tgt][0]).sum()), int(m.sum())
    res[name] = dict(n_at_least_as_high=k, n=n, fraction=k / n)
with open(sys.argv[1], 'w') as fh: json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
