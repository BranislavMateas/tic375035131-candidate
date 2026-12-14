"""Estimate the timing uncertainty of the 1.261-day dip by resampling sectors.

Usage: TIC_RAW=... python clock.py OUTPUT.csv [--margin MINUTES]

Each of the 41 two-minute light curves is detrended once, masking the primary at its fitted
FFI timing and the short dip at its BLS timing. We fit a fixed-duration, free-depth trapezoid on a
grid of period and midpoint. Sectors are drawn with replacement. The mask is centred on
the BLS timing and bounds the shift that can be measured, so the spread is indicative.
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import photometry as ph

fit = ph.fit
DRAWS, SEED = 2000, 375035131
REFERENCE = ph.T0 + round((2900 - ph.T0) / ph.P) * ph.P  # near the weighted centre of the data
SHIFT = np.arange(-60, 60.5, 1) / 1440
DRIFT = np.arange(-7.5e-5, 7.51e-5, 5e-6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--margin", type=float, default=40, help="Mask margin in minutes")
    args = parser.parse_args()
    ephem = ph.get_eph("ffionly")
    top, bottom = [], []
    for t, f, _ in fit.load_2min().values():
        primary = fit.make_mask(t, ephem, [0.0])
        dt = fit.phase_dt(t, ph.P, ph.T0)
        mask = primary | (np.abs(dt) < 0.75 * ph.D + args.margin / 1440)
        r, good, sigma, _ = fit.detrend_sector(t, f, mask, "pw_bw03")
        keep = good & ~primary & (np.abs(dt) < 0.15)
        x, r, cycle = dt[keep], r[keep], np.round((t[keep] - REFERENCE) / ph.P)
        shape = [[np.clip((ph.D / 2 - np.abs(x - s - cycle * d)) / (0.15 * ph.D), 0, 1) for s in SHIFT] for d in DRIFT]
        shape = np.array(shape, np.float32)
        top.append(-(shape @ r) / sigma**2)
        bottom.append((shape**2).sum(-1, dtype=float) / sigma**2)
    top, bottom = np.array(top), np.array(bottom)

    def best(count):
        a, b = np.tensordot(count, top, 1), np.tensordot(count, bottom, 1)
        gain = np.where(a > 0, a**2 / b, 0)
        i, j = np.unravel_index(gain.argmax(), gain.shape)
        return DRIFT[i], SHIFT[j], 1e6 * a[i, j] / b[i, j], gain[i, j]

    n = len(top)
    full = best(np.ones(n))
    zero = len(DRIFT) // 2, len(SHIFT) // 2
    gain = top.sum(0)[zero] ** 2 / bottom.sum(0)[zero]
    print("All sectors: period offset %.1e d, shift %.0f min, depth %.0f ppm, gain %.1f (%.1f at the BLS timing)"
          % (full[0], full[1] * 1440, full[2], full[3], gain))
    rng = np.random.default_rng(SEED)
    draws = np.array([best(np.bincount(rng.integers(0, n, n), minlength=n))[:2] for _ in range(DRAWS)])
    edge = (np.abs(draws[:, 0]) > 0.99 * DRIFT[-1]) | (np.abs(draws[:, 1]) > 0.99 * SHIFT[-1])
    print("Draws at the grid edge: %.3f" % edge.mean())
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["period_offset_us", "shift_min"])
        writer.writerows([[round(d * 8.64e10), round(s * 1440)] for d, s in draws])


if __name__ == "__main__":
    main()
