"""Measure both dips of TIC 375035131 in Sectors 27-39 with our own apertures.

Usage: TIC_RAW=... python apertures.py STAMPS PRF QLP OUTPUT [--controls]

STAMPS holds the files written by ffi_cutouts.py, PRF is the start_s0004 folder of the
public TESS PRF calibrations and QLP the verified light curves. The radii 1.75, 2.5 and
3 px and the 4-7 px sky annulus are those of the QLP small, standard and large apertures.

simple      sum over a circular aperture minus the median sky, corrected for crowding
difference  the same apertures after subtracting the median image, which each frame may
            shift and blur with a 3 x 3 pixel kernel plus a sky plane
joint       flux of the target from a PRF fit to the difference images that also fits
            TIC 375035137, 2.2 pixels away, so that neither contains the light of the other
neighbour   flux of TIC 375035137 from the same joint fit

Every series gets the filter, masks and box of photometry.matched (bw05, shared sectors)
and, with the same masks and box, the rotation pre-whitening and 0.3-d filter of the main
analysis (pw_bw03). The files ending in _common repeat this in matched 10-minute bins.
"""

import argparse
import csv
import glob
import re
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from wotan import flatten

sys.path.insert(0, str(Path(__file__).resolve().parent))
import photometry as ph
from ffi_cutouts import CCD, HALF

fit = ph.fit
TARGET, NEIGHBOUR = "5477414712199334016", "5477414677839595136"  # TIC 375035131, 375035137
RADII = (1.0, 1.75, 2.5, 3.0)
# Period, epoch and duration (d) of the two signals, as in photometry.matched.
SIGNALS = {"short": (ph.P, ph.T0, ph.D), "main": (3.9620626, 2560.94480, 2.27 / 24)}
FILTERS = "bw05", "pw_bw03"
SIZE = 2 * HALF + 1
Y, X = np.mgrid[:SIZE, :SIZE]
INNER = slice(1, SIZE - 1), slice(1, SIZE - 1)


def prf(folder, ccd, col, row):
    """Bilinear interpolation of the PRF grid, sampled at nine points per pixel."""
    files = {tuple(map(int, re.search(r"row(\d+)-col(\d+)", p).groups())): p
             for p in glob.glob(f"{folder}/cam4_ccd{ccd}/*.fits")}
    rows, cols = (sorted({k[i] for k in files}) for i in (0, 1))
    i, j = np.searchsorted(rows, row) - 1, np.searchsorted(cols, col) - 1
    a = (row - rows[i]) / (rows[i + 1] - rows[i])
    b = (col - cols[j]) / (cols[j + 1] - cols[j])

    def get(m, n):
        return fits.getdata(files[rows[m], cols[n]]).astype(float)

    return ((1 - a) * ((1 - b) * get(i, j) + b * get(i, j + 1))
            + a * ((1 - b) * get(i + 1, j) + b * get(i + 1, j + 1)))


def circle(x, y, r, k=20):
    """Fraction of each pixel inside a circle."""
    sub = (np.arange(k) + 0.5) / k - 0.5
    return sum(np.hypot(X + a - x, Y + b - y) < r for a in sub for b in sub) / k**2


def stars(header, corner, time):
    """Pixel positions and relative fluxes of Gaia DR3 sources at the epoch of the sector."""
    with (ph.ROOT / "data/pix/gaia_dr3_180as.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["tmag"]]

    def get(k):
        return np.array([float(r[k] or 0) for r in rows])

    years = 2000 + (np.median(time) + 2457000 - 2451545) / 365.25 - 2016
    dec = get("dec") + get("pmdec") * years / 3.6e6
    ra = get("ra") + get("pmra") * years / 3.6e6 / np.cos(np.radians(dec))
    x, y = WCS(header).all_world2pix(ra, dec, 0)
    names = [r["source_id"] for r in rows]
    mag = np.where(np.array(names) == TARGET, 13.4581, get("tmag"))  # TIC v8 for the target
    return names, x - corner[0], y - corner[1], 10 ** (-0.4 * (mag - 13.4581))


def light_curves(folder, prf_folder, sector):
    with np.load(Path(folder) / f"stamp_s{sector:04d}.npz") as z:
        header, corner = fits.Header.fromstring(str(z["header"])), z["corner"]
        time, quality, images = z["time"], z["quality"], {k: z[k] for k in ("spoc", "tica")}
        # Some SPOC frames have no TICA counterpart.
        paired = {"spoc": np.ones(len(time), bool), "tica": z["tica_gap_s"] < 60}
    names, x, y, flux = stars(header, corner, time)
    it, ib = names.index(TARGET), names.index(NEIGHBOUR)
    grid = prf(prf_folder, CCD[sector], x[it] + corner[0], y[it] + corner[1])
    near = np.where(np.hypot(x - x[it], y - y[it]) < 12)[0]
    point = {j: map_coordinates(grid, [58 + 9 * (Y - y[j]), 58 + 9 * (X - x[j])], order=1) for j in near}
    scene = sum(flux[j] * point[j] for j in near)
    distance = np.hypot(X - x[it], Y - y[it])
    sky = (distance > 4) & (distance < 7)
    plane = np.column_stack([np.ones(SIZE**2), X.ravel() - HALF, Y.ravel() - HALF])
    inner = np.zeros((SIZE, SIZE), bool)
    inner[INNER] = True
    out = {}
    for name, cube in images.items():
        good = paired[name] & (quality == 0) & np.isfinite(cube).all((0, 1))
        stack, t = cube[..., good].astype(float), time[good]
        apertures = {r: circle(x[it], y[it], r) for r in RADII}
        level = np.median(stack[sky], axis=0)
        for r, w in apertures.items():
            f = np.tensordot(w, stack - level, 2)
            share = (w * point[it]).sum() / (w * scene).sum()
            out["simple", name, r] = t, 1 + (f / np.median(f) - 1) / share
        # Counts of the target from a fit of the median image to the PRF scene.
        reference = np.median(stack, axis=2)
        weight = 1 / np.sqrt(np.maximum(reference, 1))
        design = np.column_stack([scene.ravel(), plane]) * weight.ravel()[:, None]
        counts = np.linalg.lstsq(design, (reference * weight).ravel(), rcond=None)[0][0]
        kernel = [reference[1 + b : SIZE - 1 + b, 1 + a : SIZE - 1 + a].ravel() for a in (-1, 0, 1) for b in (-1, 0, 1)]
        base = np.column_stack([*kernel, plane[inner.ravel()]])
        pixels, w = stack[inner], weight[inner][:, None]
        for hosts in ((it,), (it, ib)):
            design = np.column_stack([base, *(point[j][inner] for j in hosts)])
            c = np.linalg.pinv(design * w) @ (pixels * w)
            if len(hosts) == 2:
                out["neighbour", name, 0.0] = t, 1 + c[-1] / (counts * flux[ib])
                out["joint", name, 0.0] = t, 1 + c[-2] / counts
                continue
            change = pixels - base @ c[:-1]
            for r, a in apertures.items():
                out["difference", name, r] = t, 1 + (a[inner] @ change) / (counts * (a * point[it]).sum())
    return out


def qlp_curves(folder, sector):
    out = {}
    with fits.open(Path(folder) / f"qlp_s{sector:04d}.fits") as hdus:
        if int(hdus[0].header["TICID"]) != fit.TIC or not hdus[0].header["CALIB"].startswith("TICA"):
            raise ValueError("Unexpected QLP product")
        x, h = hdus[1].data, hdus[1].header
        for column, key in (("KSPSAP_FLUX_SML", "SMALLAP"), ("KSPSAP_FLUX", "BESTAP"), ("KSPSAP_FLUX_LAG", "LARGEAP")):
            r, inner, width = map(float, h[key].split(":"))
            if (inner, width) != (4, 3):
                raise ValueError("Unexpected QLP sky annulus")
            keep = (x["QUALITY"] == 0) & np.isfinite(x["TIME"]) & np.isfinite(x[column])
            t, f = x["TIME"][keep].astype(float), x[column][keep].astype(float)
            out["qlp", "tica", r] = t, f / np.median(f)
        # The standard aperture before the QLP spline filter.
        keep = (x["QUALITY"] == 0) & np.isfinite(x["TIME"]) & np.isfinite(x["SAP_FLUX"])
        t, f = x["TIME"][keep].astype(float), x["SAP_FLUX"][keep].astype(float)
        out["qlp-raw", "tica", 2.5] = t, f / np.median(f)
    return out


def qlp_seasons(folder):
    """The 1.261-day depth in the small, standard and large QLP apertures of all 39 sectors."""
    for path in sorted(Path(folder).glob("qlp_s*.fits")):
        with fits.open(path) as hdus:
            x, h = hdus[1].data, hdus[1].header
            column = "KSPSAP_FLUX" if "KSPSAP_FLUX" in x.columns.names else "DET_FLUX"
            row = [int(hdus[0].header["SECTOR"])]
            for suffix in ("_SML", "", "_LAG"):
                keep = (x["QUALITY"] == 0) & np.isfinite(x["TIME"]) & np.isfinite(x[column + suffix])
                t, f = x["TIME"][keep].astype(float), x[column + suffix][keep].astype(float)
                row += [v for m in FILTERS for v in measure(t, f / np.median(f), "short", method=m)]
            yield [row[0], *(h[k] for k in ("SMALLAP", "BESTAP", "LARGEAP")), *np.round(row[1:], 3)]


def restrict(curves):
    """Match within three minutes of QLP and require at least three two-minute samples per bin."""
    t = curves["qlp", "tica", 2.5][0]
    nearest = {}
    use = np.ones(len(t), bool)
    for key, (u, _) in curves.items():
        if key[0] != "spoc2min":
            i = np.clip(np.searchsorted(u, t), 1, len(u) - 1)
            i = np.where(np.abs(u[i] - t) < np.abs(u[i - 1] - t), i, i - 1)
            nearest[key] = i
            use &= np.abs(u[i] - t) < 3 / 1440
    # Average the two-minute fluxes over each 10-min frame.
    u, f = curves["spoc2min", "spoc", 0.0]
    edge = np.searchsorted(u, np.c_[t - 5 / 1440, t + 5 / 1440])
    total, count = np.r_[0, np.cumsum(f)], edge[:, 1] - edge[:, 0]
    mean = (total[edge[:, 1]] - total[edge[:, 0]]) / np.maximum(count, 1)
    use &= count >= 3
    out = {("spoc2min", "spoc", 0.0): (t[use], mean[use])}
    for key, i in nearest.items():
        out[key] = t[use], curves[key][1][i][use]
    return {k: (u, v / np.median(v)) for k, (u, v) in out.items() if k[0] != "simple"}


def measure(t, f, signal, offset=0.0, method="bw05"):
    """Depth in a box at a phase offset. Mask both signals and the trial window."""
    P, T0, D = SIGNALS[signal]
    other, = (v for k, v in SIGNALS.items() if k != signal)
    veto = np.abs(fit.phase_dt(t, *other[:2])) < 0.75 * other[2] + 0.2 / 24
    real, trial = (np.abs(fit.phase_dt(t, P, T0, o)) for o in (0.0, offset))
    mask = veto | (np.minimum(real, trial) < 0.75 * D + 0.2 / 24)
    if method == "pw_bw03":
        r, good, sigma, _ = fit.detrend_sector(t, f, mask, method)
        return ph.measure(r, good & ~veto & (trial < 0.4 * D), sigma)
    _, trend = flatten(t[~mask], f[~mask], method="biweight", window_length=0.5,
                       break_tolerance=0.4, return_trend=True)
    valid = np.isfinite(trend)
    r = f / np.interp(t, t[~mask][valid], trend[valid]) - 1
    sigma = 1.4826 * np.nanmedian(np.abs(r[~mask & np.isfinite(r)]))
    return ph.measure(r, ~veto & (np.abs(r) < 5 * sigma) & (trial < 0.4 * D), sigma)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("stamps", "prf", "qlp", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--controls", action="store_true", help="Repeat the fit at 160 shifted phases")
    parser.add_argument("--only", choices=("own", "common"), help="Process one set of cadences")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.only:
        with (args.output / "qlp_apertures.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            names = [f"{a}_{m}{e}" for a in ("small", "standard", "large") for m in FILTERS for e in ("", "_white")]
            writer.writerow(["sector", "small_aperture", "standard_aperture", "large_aperture", *names])
            writer.writerows(qlp_seasons(args.qlp))
    short, image = fit.load_2min(), fit.load_ffi()
    series = {s: {("spoc2min", "spoc", 0.0): short[s][:2], ("tess-spoc", "spoc", 0.0): image[s][:2],
                  **qlp_curves(args.qlp, s), **light_curves(args.stamps, args.prf, s)} for s in CCD}
    # Each reduction on its own good cadences, then all of them on the same frames.
    for name, sample in (("", series), ("_common", {s: restrict(v) for s, v in series.items()})):
        if args.only and args.only != (name.lstrip("_") or "own"):
            continue
        with (args.output / f"apertures{name}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["sector", "method", "images", "radius_px", "filter",
                             "short", "short_white", "main", "main_white"])
            for s, curves in sample.items():
                for key, (t, f) in curves.items():
                    for m in FILTERS:
                        depths = [v for k in SIGNALS for v in measure(t, f, k, method=m)]
                        writer.writerow([s, *key, m, *np.round(depths, 3)])
        if not args.controls:
            continue
        with (args.output / f"aperture_controls{name}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            keys = [(*key, m, k) for m in FILTERS for key in sample[27] for k in SIGNALS]
            writer.writerow(["phase", *("_".join(map(str, k)) for k in keys)])
            for offset in np.linspace(0.12, 0.88, 160):
                row = []
                for *key, m, k in keys:
                    d, e = np.array([measure(*v[tuple(key)], k, offset, m) for v in sample.values()]).T
                    row.append(round(np.average(d, weights=e**-2), 2))
                writer.writerow([offset, *row])
                stream.flush()

if __name__ == "__main__":
    main()
