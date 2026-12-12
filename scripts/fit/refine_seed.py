"""Reproduce the preliminary two-minute mask seed, including the later sectors.

This reconstructs the historical BLS refinement around the early FFI estimate.
The orbits tested in the unmasked --bls check do not depend on these values.
"""
import numpy as np
from astropy.timeseries import BoxLeastSquares
from wotan import flatten
from common import load_2min


def refine():
    series = []
    data = load_2min()
    expected = [*range(1, 14), 27, *range(29, 38), 39, *range(62, 70), 87, 89, 90, *range(93, 99)]
    for sector in expected:
        t, flux, _ = data[sector]
        residual = flatten(t, flux, method='biweight', window_length=0.5, break_tolerance=0.4) - 1
        scatter = 1.4826 * np.nanmedian(np.abs(residual))
        keep = np.isfinite(residual) & (residual < 4 * scatter)
        series.append((t[keep], residual[keep], np.full(keep.sum(), scatter)))
    t, y, dy = map(np.concatenate, zip(*series))
    periods = np.linspace(3.962048 - 4e-4, 3.962048 + 4e-4, 4001)
    durations = np.array([0.6, 0.8, 1, 1.2]) * 1.7 / 24
    fit = BoxLeastSquares(t, y, dy).power(periods, durations, objective='snr', oversample=30)
    idx = np.argmax(fit.power)
    near = periods[fit.power > fit.power[idx] - 1]
    period, epoch = periods[idx], fit.transit_time[idx]
    epoch += np.round((np.median(t) - epoch) / period) * period
    return period, epoch, np.ptp(near) / 2


if __name__ == '__main__':
    period, epoch, half_width = refine()
    print(f'P={period:.6f} d, T0={epoch:.4f} BTJD, peak half-width={half_width:.6f} d')
