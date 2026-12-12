"""Readers for the BHAC15 (Baraffe et al. 2015) isochrone (Gaia bands) and track files."""
import numpy as np, re
import os
from pathlib import Path
DL = Path(os.environ.get('TIC_BHAC15', Path(__file__).resolve().parents[2] / 'local/star/raw/dl'))
def read_iso(fn=DL / 'BHAC15_iso.GAIA'):
    iso, age, cols = {}, None, None
    for line in open(fn):
        m = re.search(r't \(Gyr\) =\s*([0-9.]+)', line)
        if m: age = float(m.group(1)); iso[age] = []; continue
        if line.strip().startswith('! M/Ms'): cols = line.replace('!', '').split(); continue
        if age is not None and line.strip() and not line.strip().startswith('!'):
            iso[age].append([float(v) for v in line.split()])
    return {a: dict(zip(cols, np.array(v).T)) for a, v in iso.items()}, cols
def read_tracks(fn=DL / 'BHAC15_tracks+structure'):
    rows = []
    for line in open(fn):
        s = line.split()
        if len(s) == 13 and not line.strip().startswith('!'):
            try: rows.append([float(v) for v in s])
            except ValueError: pass
    a = np.array(rows)
    return dict(M=a[:, 0], logt=a[:, 1], Teff=a[:, 2], logL=a[:, 3], logg=a[:, 4], R=a[:, 5], logLi=a[:, 6])
