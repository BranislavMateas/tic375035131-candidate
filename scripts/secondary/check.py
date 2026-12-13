"""Summarize the archived weak-signal measurements without downloading raw FITS files."""

import csv
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data/secondary"


def read(name):
    with (DATA / name).open() as stream:
        return list(csv.DictReader(stream))


def combine(rows, key):
    d = np.array([float(r[key]) for r in rows])
    e = np.array([float(r[key + "_white"]) for r in rows])
    w = e**-2
    return np.average(d, weights=w), 1 / np.sqrt(w.sum())


def photometry():
    sectors = read("sectors.csv")
    controls = read("control_depths.csv")
    np.testing.assert_allclose([float(r["phase"]) for r in controls], np.linspace(0.12, 0.88, 160))
    result = {"positive_sectors": sum(float(r["masked"]) > 0 for r in sectors)}
    paired = [r for r in sectors if r["qlp"]]
    if len({r["sector"] for r in sectors}) != 41 or len(sectors) != 41 or len(paired) != 39:
        raise ValueError("Unexpected sector coverage")
    for group in ("all", "early", "late"):
        subset = [
            r for r in sectors if group == "all" or (int(r["sector"]) >= 87) == (group == "late")
        ]
        shared = [r for r in subset if r["qlp"]]
        values = {"shared_sectors": len(shared)}
        for key in ("spoc", "qlp"):
            values[key + "_depth_white_ppm"] = np.round(combine(shared, key), 3).tolist()
        gaps = []
        for i in range(len(shared)):
            left = shared[:i] + shared[i + 1 :]
            gaps.append(combine(left, "spoc")[0] - combine(left, "qlp")[0])
        values["omit_one_gap_range_ppm"] = np.round([min(gaps), max(gaps)], 3).tolist()
        if group != "early":
            depth, white = combine(subset, "masked")
            null = np.array([float(r[group + "_ppm"]) for r in controls])
            values["masked"] = {
                "depth_ppm": round(depth, 3),
                "white_ppm": round(white, 3),
                "control_mean_ppm": round(null.mean(), 3),
                "control_std_ppm": round(null.std(), 3),
                "score": round((depth - null.mean()) / null.std(), 3),
            }
        result[group] = values
    return result


def centroids(name):
    rows = read(name)
    (target,) = [r for r in rows if r["name"] == "target"]
    if name == "prf375.csv":
        others = [r for r in rows if r["name"].startswith("TIC ")]
    else:
        others = [r for r in rows if r["name"] != "target" and float(r["sep"]) <= 60]
    if not all(r["npt"] == target["npt"] for r in others):
        raise ValueError("Incomplete centroid coverage")
    return {
        "target_chi2": round(float(target["chi2"]), 3),
        "coordinates": int(target["npt"]),
        "delta_chi2": {
            r["source_id"]: round(float(r["chi2"]) - float(target["chi2"]), 3)
            for r in others
            if float(r["eps_median"]) <= 1
        },
        "infeasible": [r["source_id"] for r in others if float(r["eps_median"]) > 1],
    }


def field():
    stars = json.loads((DATA / "field/scene.json").read_text())
    ids = {int(r["ID"]) for r in stars if r["disposition"] != "DUPLICATE"}
    if 1201274036 in ids or not {199547576, 1201274035} <= ids:
        raise ValueError("Incorrect treatment of split TIC source")
    trials = []
    for seed in range(1, 4):
        rows = read(f"field/motion_{seed}.csv")
        if not {int(r["ID"]) for r in rows} <= ids:
            raise ValueError("Unexpected TIC in scenarios")
        np.testing.assert_allclose(sum(float(r["prob"]) for r in rows), 1, rtol=1.0e-10)
        planet = sum(float(r["prob"]) for r in rows if r["scenario"] in ("TP", "PTP", "DTP"))
        near = sum(float(r["prob"]) for r in rows if r["ID"] != "199547573")
        pair = sum(float(r["prob"]) for r in rows if r["ID"] in ("199547576", "1201274035"))
        trials.append((1 - planet, near, 1 - planet / (1 - near), pair))
    fpp, nfpp, conditional, pair = np.mean(trials, axis=0)
    return {
        "fpp": round(fpp, 7),
        "nfpp": round(nfpp, 7),
        "conditional": round(conditional, 7),
        "fpp_range": np.round([min(trials)[0], max(trials)[0]], 7).tolist(),
        "pair_share_of_nfpp": round(pair / nfpp, 7),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "short": photometry(),
                "short_centroids": centroids("prf375.csv"),
                "tic199547573_centroids": centroids("prf199.csv"),
                "tic199547573_model": field(),
            },
            indent=2,
            allow_nan=False,
        )
    )
