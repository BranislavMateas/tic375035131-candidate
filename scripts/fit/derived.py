#!/usr/bin/env python3
"""Derived quantities quoted in the paper that need only archived files.

Surface gravity of the stellar solutions, the SDSS BOSS Net gravity, candidate
radii for three stellar radii, the effect of the stellar-density prior and the
2027 timing of the two solution families in the chain that allows grazing transits,
and the orbit and irradiation of Table 4.
Usage: python scripts/fit/derived.py > data/fit/derived.json
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RSUN_REARTH = 109.076                 # IAU 2015 nominal radii
LOGG_SUN = 4.438
L_STAR, TEFF, TEFF_SUN = 0.0233, 3220.0, 5772.0
P_DAYS = 3.9620626


def logg(m, r):
    return LOGG_SUN + np.log10(m / r**2)


def split_normal(rng, med, up, lo, n):
    x = rng.normal(size=n)
    return med + np.where(x > 0, x * up, x * lo)


def quantiles(x, w=None, ps=(2.5, 16, 50, 84, 97.5)):
    i = np.argsort(x)
    c = np.cumsum(np.ones(x.size) if w is None else w[i])
    return [round(float(v), 4) for v in np.interp(np.array(ps) / 100, c / c[-1], x[i])]


def main():
    rng = np.random.default_rng(20261218)
    n = 400_000
    m, r = split_normal(rng, 0.18, 0.10, 0.07, n), rng.normal(0.49, 0.05, n)
    ok = (m > 0.03) & (r > 0.25)
    sdss = json.loads((ROOT / "data/external/sdss_dr20.json").read_text())["TIC_375035131"]["boss_net_boss_visit"]
    r_sb = np.sqrt(L_STAR) * (TEFF_SUN / TEFF) ** 2
    mass = 10 ** (sdss["logg"] - LOGG_SUN) * r_sb**2

    post = np.load(ROOT / "data/fit/post_2min_pw_bw03_all_null_ng.npz")
    k, rho, b = post["k"], post["rho"], post["b"]
    many = np.tile(k, 100)                  # repeated draws against Monte Carlo noise
    radii = {"stefan_boltzmann_0.49_0.05": rng.normal(0.49, 0.05, many.size), "track_30Myr_0.454": np.full(many.size, 0.454),
             "track_45Myr_0.436": np.full(many.size, 0.436), "tic_0.431_0.013": rng.normal(0.431, 0.013, many.size)}
    mixed = np.load(ROOT / "data/fit/post_2min_pw_bw03_all_null.npz")
    grazing = mixed["b"] > 1 - mixed["k"]
    late = {day: 1440 * (mixed["T0"] + n * mixed["P"]) for day, n in (("2027-01-13", 469), ("2027-12-29", 557))}
    draw = np.random.default_rng(20261219)  # separate stream, so the values above stay as they were
    size = 2_000_000
    free = split_normal(draw, 0.18, 0.10, 0.07, size)
    lum = draw.normal(L_STAR, 0.0022, size)

    def orbit(mass, light):
        a = (mass * (P_DAYS / 365.25) ** 2) ** (1 / 3)
        s = light / a**2
        return {"a_au": quantiles(a), "insolation_earth": quantiles(s), "t_eq_k_zero_albedo": quantiles(278.3 * s**0.25)}
    keep = free > 0.03
    out = {
        "quantiles": [2.5, 16, 50, 84, 97.5],
        "logg_free_age": quantiles(logg(m[ok], r[ok])),
        "logg_tracks_30_45Myr": [round(float(logg(0.260, 0.454)), 3), round(float(logg(0.312, 0.436)), 3)],
        "logg_track_masses_with_r_0.49": [round(float(logg(0.260, 0.49)), 3), round(float(logg(0.312, 0.49)), 3)],
        "logg_tic": round(float(logg(0.426, 0.431)), 3),
        "boss_net": {"teff": sdss["teff"], "logg": sdss["logg"], "r_stefan_boltzmann": round(float(r_sb), 4),
                     "mass_single_msun": round(float(mass), 3), "mass_each_of_equal_pair_msun": round(float(mass / 2), 3)},
        "rp_rearth": {name: quantiles(many * rs * RSUN_REARTH) for name, rs in radii.items()},
        "orbit": {"tracks_mass_uniform_0.26_0.31": orbit(draw.uniform(0.26, 0.31, size), lum),
                  "free_age_mass_split_normal_above_0.03": orbit(free[keep], lum[keep])},
        "density_prior": {
            "uniform_log_density": {"rho": quantiles(rho), "b": quantiles(b), "k": quantiles(k),
                                    "p_rho_above_3.9": round(float((rho > 3.9).mean()), 4)},
            "uniform_density": {"rho": quantiles(rho, rho), "b": quantiles(b, rho), "k": quantiles(k, rho),
                                "p_rho_above_3.9": round(float(rho[rho > 3.9].sum() / rho.sum()), 4),
                                "effective_samples": round(float(rho.sum() ** 2 / (rho**2).sum()))}},
        "grazing_family_unconverged_chain": {
            "fraction": round(float(grazing.mean()), 3), "rho": quantiles(mixed["rho"][grazing]),
            "sd_min": {d: round(float(t[grazing].std()), 1) for d, t in late.items()},
            "minus_non_grazing_min": {d: round(float(np.median(t[grazing]) - np.median(t[~grazing])), 1) for d, t in late.items()}},
    }
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
