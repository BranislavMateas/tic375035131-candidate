"""Rebuild or replay the TIC 199547573 field test. Keep input order fixed for the RNG."""

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data/secondary/field"


def rebuild(rows, destination):
    """Project TIC positions from epoch J2000 to each 2-minute aperture."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from wotan import flatten

    ra, dec, pmra, pmdec = [
        np.array([r[k] or 0 for r in rows]) for k in ("ra", "dec", "pmRA", "pmDEC")
    ]
    period, zero, duration = 2.643446, 2813.55397, 1.486 / 24
    phase, flux, geometry = [], [], {}
    source = Path(os.environ["TIC_RAW"]) / "spoc2min"
    manifest = (DATA / "fits.sha256").read_text().splitlines()
    for entry in manifest:
        digest, name = entry.split()
        path = source / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected product {name}")
        with fits.open(path) as hdus:
            x = hdus[1].data
            s = hdus[0].header["SECTOR"]
            use = (x["QUALITY"] == 0) & np.isfinite(x["PDCSAP_FLUX"])
            t, f = x["TIME"][use].astype(float), x["PDCSAP_FLUX"][use].astype(float)
            f /= np.median(f)
            ph = (t - zero + 0.5 * period) % period - 0.5 * period
            base = np.abs(ph) >= 0.75 * duration
            _, trend = flatten(
                t[base],
                f[base],
                method="biweight",
                window_length=0.5,
                break_tolerance=0.4,
                return_trend=True,
            )
            valid = np.isfinite(trend)
            r = f / np.interp(t, t[base][valid], trend[valid])
            good = np.isfinite(r)
            good &= np.abs(r - 1) < 5 * 1.4826 * np.median(np.abs(r[good] - 1))
            phase.extend(ph[good])
            flux.extend(r[good])
            y, x = np.where((hdus[2].data & 2) > 0)
            geometry[f"ap{s}"] = np.c_[x, y]
            years = (np.median(t) + 2457000 - 2451545) / 365.25
            sky = np.c_[
                ra + pmra * years / 3.6e6 / np.cos(np.deg2rad(dec)), dec + pmdec * years / 3.6e6
            ]
            geometry[f"pm{s}"] = WCS(hdus[2].header).all_world2pix(sky, 0)
    if len(geometry) != 48:
        raise ValueError("Expected 24 distinct sectors")
    ph, f = np.array(phase), np.array(flux)
    edges = np.arange(-0.25, 0.2501, 10 / 1440)
    index = np.digitize(ph, edges)
    bins = [index == i for i in range(1, len(edges)) if (index == i).sum() > 10]
    bt = np.array([ph[b].mean() for b in bins])
    bf = np.array([f[b].mean() for b in bins])
    er = np.median([f[b].std() / np.sqrt(b.sum()) for b in bins])
    np.savez_compressed(destination, bt=bt, bf=bf, er=er, **geometry)


def simulate(rows, archive, output, seeds):
    import pandas as pd
    from triceratops.triceratops import target

    # Supply the archived inputs instead of querying the changing online catalogues.
    model = target.__new__(target)
    model.ID, model.mission = 199547573, "TESS"
    model.trilegal_fname = str(DATA / "199547573_gaia_background.csv")
    model.trilegal_url = None
    model.stars = pd.DataFrame(rows)
    model.stars["ID"] = model.stars.ID.astype(str)
    model.estimate_stellar_params()
    keep = (model.stars.disposition != "DUPLICATE").to_numpy()
    model.stars = model.stars[keep].reset_index(drop=True)
    with np.load(archive) as q:
        sectors = sorted(int(k[2:]) for k in q.files if k.startswith("pm"))
        if len(sectors) != 24 or len(q["bt"]) != 72 or model.stars.ID.iloc[0] != "199547573":
            raise ValueError("Unexpected star order, sector coverage or bin count")
        model.pix_coords = [q[f"pm{s}"][keep] for s in sectors]
        model.calc_depths(tdepth=0.0007, all_ap_pixels=[q[f"ap{s}"] for s in sectors])
        for seed in seeds:
            np.random.seed(seed)
            model.calc_probs(
                time=q["bt"],
                flux_0=q["bf"],
                flux_err_0=float(q["er"]),
                P_orb=2.643446,
                N=1000000,
                parallel=True,
                verbose=0,
                exptime=10 / 1440,
                contrast_curve_file=str(DATA / "robo.csv"),
                filt="TESS",
            )
            if model.FPP_degenerate:
                raise ValueError(f"Degenerate run for seed {seed}")
            model.probs[["ID", "scenario", "prob"]].to_csv(
                output / f"motion_{seed}.csv", index=False
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rebuild", action="store_true", help="Rebuild photometry from TIC_RAW")
    parser.add_argument("--seeds", nargs="+", type=int, help="Run the model for these seeds")
    args = parser.parse_args()
    if not (args.rebuild or args.seeds):
        parser.error("Choose --rebuild and/or --seeds")
    args.output.mkdir(parents=True, exist_ok=True)
    rows = json.loads((DATA / "scene.json").read_text())
    archive = DATA / "photometry.npz"
    if args.rebuild:
        archive = args.output / "photometry.npz"
        rebuild(rows, archive)
    if args.seeds:
        simulate(rows, archive, args.output, args.seeds)
