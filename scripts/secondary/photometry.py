"""Measure the 1.261-day dip in TIC 375035131 from raw SPOC, TESS-SPOC FFI and cached QLP files."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from wotan import flatten

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/fit"))
import common as fit
from prep import get_eph

PEAK = json.loads((ROOT / "data/search/tic375035131_peaks.json").read_text())["peaks"][1]
P, T0, D = PEAK["P"], PEAK["t0"], PEAK["dur_h"] / 24
SECTORS = (
    set(range(1, 14))
    | {27, 39, 87, 89, 90}
    | set(range(29, 38))
    | set(range(62, 70))
    | set(range(93, 99))
)


def measure(residual, use, sigma):
    if not use.any() or not np.isfinite(sigma) or sigma <= 0:
        raise ValueError("Invalid noise estimate or empty box")
    return -1e6 * residual[use].mean(), 1e6 * sigma / np.sqrt(use.sum())


def masked(t, f, primary, offset):
    # Every trial protects the real weak event and the shifted test window.
    weak = np.abs(fit.phase_dt(t, P, T0))
    trial = np.abs(fit.phase_dt(t, P, T0, offset))
    mask = primary | (np.minimum(weak, trial) < 0.75 * D + 0.25 / 24)
    r, good, sigma, _ = fit.detrend_sector(t, f, mask, "pw_bw03")
    return measure(r, good & ~primary & (trial < 0.4 * D), sigma)


def matched(t, f):
    # Common final filter on each pipeline's own normalized flux and sampling.
    primary = np.abs(fit.phase_dt(t, 3.9620626, 2560.94480)) < (0.75 * 2.27 + 0.2) / 24
    dt = np.abs(fit.phase_dt(t, P, T0))
    mask = primary | (dt < 0.75 * D + 0.2 / 24)
    _, trend = flatten(
        t[~mask],
        f[~mask],
        method="biweight",
        window_length=0.5,
        break_tolerance=0.4,
        return_trend=True,
    )
    valid = np.isfinite(trend)
    r = f / np.interp(t, t[~mask][valid], trend[valid]) - 1
    sigma = 1.4826 * np.nanmedian(np.abs(r[~mask & np.isfinite(r)]))
    return measure(r, ~primary & (np.abs(r) < 5 * sigma) & (dt < 0.4 * D), sigma)


def load_qlp(folder):
    result = {}
    for path in sorted(folder.glob("qlp_s*.fits")):
        with fits.open(path) as hdus:
            sector = int(hdus[0].header["SECTOR"])
            x = hdus[1].data
            col = "KSPSAP_FLUX" if "KSPSAP_FLUX" in x.columns.names else "DET_FLUX"
            keep = (x["QUALITY"] == 0) & np.isfinite(x["TIME"]) & np.isfinite(x[col])
            t, f = x["TIME"][keep].astype(float), x[col][keep].astype(float)
            if sector in result or int(hdus[0].header["TICID"]) != fit.TIC:
                raise ValueError(f"Duplicate sector or wrong target in {path}")
            result[sector] = t, f / np.median(f)
    if set(result) != SECTORS - {3, 94}:
        raise ValueError("Expected the 39 QLP sectors used for the paper")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qlp", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--controls", action="store_true", help="Repeat all 160 detrendings")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    spoc = fit.load_2min()
    if set(spoc) != SECTORS:
        raise ValueError("Expected all 41 SPOC sectors")
    qlp = load_qlp(args.qlp)
    ffi = fit.load_ffi()
    if set(ffi) != {s for s in SECTORS if s < 87}:
        raise ValueError("Expected the 32 TESS-SPOC FFI sectors used for the paper")
    ephem = get_eph("ffionly")
    series = {s: (t, f, fit.make_mask(t, ephem, [0.0])) for s, (t, f, _) in spoc.items()}
    with (args.output / "sectors.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["sector", "masked", "masked_white", "spoc", "spoc_white", "qlp", "qlp_white",
             "ffi", "ffi_white"]
        )
        for s, args_s in sorted(series.items()):
            pair = (*matched(*args_s[:2]), *matched(*qlp[s])) if s in qlp else ("",) * 4
            # TESS-SPOC light curves from the same images as QLP, averaged to 10 min or longer.
            image = matched(*ffi[s][:2]) if s in qlp and s in ffi else ("",) * 2
            writer.writerow([s, *masked(*args_s, 0), *pair, *image])
    if args.controls:
        with (args.output / "control_depths.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["phase", "all_ppm", "late_ppm"])
            for offset in np.linspace(0.12, 0.88, 160):
                d, e = np.array([masked(*args_s, offset) for args_s in series.values()]).T
                late = np.array(list(series)) >= 87
                writer.writerow(
                    [
                        offset,
                        np.average(d, weights=e**-2),
                        np.average(d[late], weights=e[late] ** -2),
                    ]
                )


if __name__ == "__main__":
    main()
