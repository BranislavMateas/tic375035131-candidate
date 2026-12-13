"""Summarize the archived weak-signal measurements without downloading raw FITS files."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as chi_square

DATA = Path(__file__).resolve().parents[2] / "data/secondary"


def read(name):
    with (DATA / name).open() as stream:
        return list(csv.DictReader(stream))


def combine(rows, key):
    d = np.array([float(r[key]) for r in rows])
    e = np.array([float(r[key + "_white"]) for r in rows])
    if not np.all(np.isfinite(d) & np.isfinite(e) & (e > 0)):
        raise ValueError(f"Invalid depth or white-noise error for {key}")
    w = e**-2
    return np.average(d, weights=w), 1 / np.sqrt(w.sum())


def photometry():
    sectors = read("sectors.csv")
    controls = read("control_depths.csv")
    np.testing.assert_allclose(
        [float(r["phase"]) for r in controls], np.linspace(0.12, 0.88, 160)
    )
    result = {"positive_sectors": sum(float(r["masked"]) > 0 for r in sectors)}
    expected = {
        int(row.split("-s")[1][:4])
        for row in (DATA / "spoc.sha256").read_text().splitlines()
    }
    qlp = [
        int(row.split("/")[3][1:])
        for row in (DATA / "qlp.sha256").read_text().splitlines()
    ]
    if sorted(qlp) != sorted(expected - {3, 94}):
        raise ValueError("Inconsistent QLP manifest")
    if len(expected) != 41 or sorted(int(r["sector"]) for r in sectors) != sorted(
        expected
    ):
        raise ValueError("Unexpected SPOC sector coverage")
    for r in sectors:
        paired = int(r["sector"]) not in (3, 94)
        if any(
            bool(r[k]) != paired for k in ("spoc", "qlp", "spoc_white", "qlp_white")
        ):
            raise ValueError(f"Unexpected comparison coverage in sector {r['sector']}")
        if any(bool(r[k]) != (paired and int(r["sector"]) < 87) for k in ("ffi", "ffi_white")):
            raise ValueError(f"Unexpected FFI coverage in sector {r['sector']}")
    result["season_depths_ppm"] = {
        f"S{lo}-{hi}": round(
            combine([r for r in sectors if lo <= int(r["sector"]) <= hi], "masked")[0],
            3,
        )
        for lo, hi in [(1, 13), (27, 39), (62, 69), (87, 98)]
    }
    masked_mean = combine(sectors, "masked")[0]
    result["masked_constant_depth_chi2"] = round(
        sum(
            ((float(row["masked"]) - masked_mean) / float(row["masked_white"])) ** 2
            for row in sectors
        ),
        3,
    )
    result["masked_constant_depth_dof"] = len(sectors) - 1
    result["shared_seasons"] = {}
    for lo, hi in [(1, 13), (27, 39), (62, 69), (87, 98)]:
        shared = [r for r in sectors if lo <= int(r["sector"]) <= hi and r["qlp"]]
        keys = [k for k in ("spoc", "ffi", "qlp") if shared[0][k]]
        result["shared_seasons"][f"S{lo}-{hi}"] = {
            "shared_sectors": len(shared),
            **{k + "_depth_white_ppm": np.round(combine(shared, k), 3).tolist() for k in keys},
            "positive_sectors": {k: sum(float(r[k]) > 0 for r in shared) for k in keys},
        }
    early = [r for r in sectors if r["ffi"]]
    result["ffi_S1-69_depth_white_ppm"] = np.round(combine(early, "ffi"), 3).tolist()
    result["S1-69_scatter_over_white"] = {}
    for key in ("spoc", "ffi", "qlp"):
        mean = combine(early, key)[0]
        excess = sum(((float(r[key]) - mean) / float(r[key + "_white"])) ** 2 for r in early)
        result["S1-69_scatter_over_white"][key] = round(np.sqrt(excess / (len(early) - 1)), 3)
    rest = [r for r in sectors if r["qlp"] and not 27 <= int(r["sector"]) <= 39]
    a, b = combine(rest, "spoc"), combine(rest, "qlp")
    result["gap_outside_S27-39_white_ppm"] = np.round([a[0] - b[0], np.hypot(a[1], b[1])], 3).tolist()
    for group in ("all", "early", "late"):
        subset = [
            r
            for r in sectors
            if group == "all" or (int(r["sector"]) >= 87) == (group == "late")
        ]
        shared = [r for r in subset if r["qlp"]]
        values = {"shared_sectors": len(shared)}
        for key in ("spoc", "qlp"):
            values[key + "_depth_white_ppm"] = np.round(
                combine(shared, key), 3
            ).tolist()
        values["equal_weight_gap_ppm"] = round(
            np.mean([float(r["spoc"]) - float(r["qlp"]) for r in shared]), 3
        )
        gaps = []
        for i in range(len(shared)):
            left = shared[:i] + shared[i + 1 :]
            gaps.append(combine(left, "spoc")[0] - combine(left, "qlp")[0])
        values["omit_one_gap_range_ppm"] = np.round([min(gaps), max(gaps)], 3).tolist()
        # Delete the same sector from both reductions, refitting both weighted means.
        values["paired_jackknife_se_ppm"] = round(
            np.sqrt(len(gaps) - 1) * np.std(gaps), 3
        )
        if group != "early":
            depth, white = combine(subset, "masked")
            null = np.array([float(r[group + "_ppm"]) for r in controls])
            if not np.isfinite(null).all() or null.std() <= 0:
                raise ValueError(f"Invalid {group} control depths")
            values["masked"] = {
                "depth_ppm": round(depth, 3),
                "white_ppm": round(white, 3),
                "control_mean_ppm": round(null.mean(), 3),
                "control_std_ppm": round(null.std(), 3),
                "score": round((depth - null.mean()) / null.std(), 3),
            }
        result[group] = values
    return result


def shift_checks(name, target, others, trial_ppm):
    """Check sector predictions and test a fixed intrinsic eclipse per possible host."""
    with np.load(DATA / name.replace("prf", "shifts").replace(".csv", ".npz")) as z:
        ids = z["source_id"].tolist()
        sector, depth, error, crowd = (
            z[k] for k in ("sector", "depth", "error", "crowd")
        )
        obs, pred, cov = z["observed_mas"], z["predicted_mas"], z["covariance_mas2"]
        fraction = z["fraction"]
    sectors = "spoc.sha256" if name == "prf375.csv" else "field/fits.sha256"
    expected = [
        int(row.split("-s")[1][:4]) for row in (DATA / sectors).read_text().splitlines()
    ]
    if sorted(sector) != sorted(expected) or len(set(ids)) != len(ids):
        raise ValueError("Invalid centroid inputs")
    if not (
        np.all(error > 0)
        and np.all(crowd > 0)
        and np.all((fraction > 0) & (fraction < 1))
    ):
        raise ValueError("Invalid centroid error or flux fraction")
    w = error**-2
    measured = np.average(depth, weights=w)
    inv = np.linalg.inv(cov)

    def chi2(shifts):
        delta = obs - shifts
        return np.einsum("...si,sij,...sj->...", delta, inv, delta)

    idx = [ids.index(int(r["source_id"])) for r in [target, *others]]
    np.testing.assert_allclose(
        chi2(pred)[idx], [float(r["chi2"]) for r in [target, *others]]
    )
    apparent = measured * crowd
    eps = np.median(apparent / fraction, axis=1)
    np.testing.assert_allclose(
        eps[idx], [float(r["eps_median"]) for r in [target, *others]]
    )

    # Fit the fraction lost by each source using sector depths alone. Rescale
    # centroid shifts by the change in aperture depth D/(1-D), retaining covariances.
    profile = fraction / crowd
    intrinsic = np.clip(
        np.sum(w * profile * depth, axis=1) / np.sum(w * profile**2, axis=1), 0, 1
    )
    dip = intrinsic[:, None] * fraction

    def rescaled_chi2(d):
        scale = d / (1 - d) * (1 - apparent) / apparent
        return chi2(pred * scale[..., None])

    fixed = rescaled_chi2(dip)
    values = chi2(pred)
    result = {
        "zero_shift_chi2": round(chi2(np.zeros_like(obs)), 3),
        "upper_tail_p": {
            str(ids[i]): float(f"{chi_square.sf(values[i], obs.size):.3g}") for i in idx if eps[i] <= 1
        },
        "local_depth_white_ppm": np.round(
            [measured * 1e6, 1e6 / np.sqrt(w.sum())], 3
        ).tolist(),
        "fixed_intrinsic_delta_chi2": {
            str(ids[i]): round(fixed[i] - fixed[idx[0]], 3)
            for i in idx[1:]
            if eps[i] <= 1
        },
    }

    if trial_ppm is not None:
        trial = rescaled_chi2(trial_ppm * 1e-6 * crowd)
        result["sensitivity_depth_ppm"] = trial_ppm
        result["sensitivity_delta_chi2"] = {
            str(ids[i]): round(trial[i] - trial[idx[0]], 3) for i in idx[1:]
        }
    return result


def centroids(name, trial_ppm=None):
    rows = read(name)
    (target,) = [r for r in rows if r["name"] == "target"]
    if name == "prf375.csv":
        others = [r for r in rows if r["name"].startswith("TIC ")]
    else:
        others = [r for r in rows if r["name"] != "target" and float(r["sep"]) <= 60]
    ncoords, count = (82, 3) if name == "prf375.csv" else (48, 8)
    if len({r["source_id"] for r in others}) != count or len(others) != count:
        raise ValueError("Unexpected number of centroid hypotheses")
    if any(int(r["npt"]) != ncoords for r in [target, *others]):
        raise ValueError("Incomplete centroid coverage")
    return {
        **shift_checks(name, target, others, trial_ppm),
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
    ids = {int(r["ID"]): r["GAIA"] for r in stars if r["disposition"] != "DUPLICATE"}
    (duplicate,) = [r for r in stars if r["disposition"] == "DUPLICATE"]
    if (
        len(stars) != 52
        or len(ids) != 51
        or duplicate["ID"] != 1201274036
        or duplicate["duplicate_id"] != 199547576
        or duplicate["GAIA"] != ids[199547576]
        or ids[199547576] == ids[1201274035]
    ):
        raise ValueError("Incorrect treatment of split TIC source")
    nearby = {
        r["source_id"]
        for r in read("prf199.csv")
        if r["name"] != "target"
        and float(r["sep"]) <= 60
        and float(r["eps_median"]) <= 1
    }
    target_scenarios = {
        label
        for prefix in ("", "P", "S", "D", "B")
        for label in (prefix + "TP", prefix + "EB", prefix + "EBx2P")
    }
    trials = []
    for seed in range(1, 4):
        rows = read(f"field/motion_{seed}.csv")
        model_ids = {int(r["ID"]) for r in rows} - {199547573}
        if len(model_ids) != 7 or {ids.get(i) for i in model_ids} != nearby:
            raise ValueError("Model neighbours and centroid hypotheses disagree")
        expected = {(199547573, s) for s in target_scenarios}
        expected.update((i, s) for i in model_ids for s in ("NTP", "NEB", "NEBx2P"))
        if (
            len(rows) != len(expected)
            or {(int(r["ID"]), r["scenario"]) for r in rows} != expected
        ):
            raise ValueError("Missing, duplicate or misassigned model scenario")
        if any(not 0 <= float(r["prob"]) <= 1 for r in rows):
            raise ValueError("Invalid scenario probability")
        np.testing.assert_allclose(sum(float(r["prob"]) for r in rows), 1, rtol=1.0e-10)
        planet = sum(
            float(r["prob"]) for r in rows if r["scenario"] in ("TP", "PTP", "DTP")
        )
        near = sum(float(r["prob"]) for r in rows if int(r["ID"]) != 199547573)
        pair = sum(
            float(r["prob"]) for r in rows if int(r["ID"]) in (199547576, 1201274035)
        )
        if not 0 < near < 1:
            raise ValueError("Undefined conditional field probability")
        trials.append((1 - planet, near, 1 - planet / (1 - near), pair))
    fpp, nfpp, conditional, pair = np.mean(trials, axis=0)
    return {
        "fpp": round(fpp, 7),
        "nfpp": round(nfpp, 7),
        "conditional": round(conditional, 7),
        "fpp_range": np.round(
            [min(t[0] for t in trials), max(t[0] for t in trials)], 7
        ).tolist(),
        "pair_share_of_nfpp": round(pair / nfpp, 7),
    }


def apertures():
    """Sectors 27-39 in all reductions, with the same statistic at 160 shifted phases."""
    rows, controls = read("apertures.csv"), read("aperture_controls.csv")
    np.testing.assert_allclose([float(r["phase"]) for r in controls], np.linspace(0.12, 0.88, 160))
    series = list(dict.fromkeys((r["method"], r["images"], r["radius_px"], r["filter"]) for r in rows))
    expected = {27, *range(29, 38), 39}
    result, depth, null = {}, {}, {}
    for key in series:
        subset = [r for r in rows if (r["method"], r["images"], r["radius_px"], r["filter"]) == key]
        if len(subset) != 11 or {int(r["sector"]) for r in subset} != expected:
            raise ValueError(f"Unexpected coverage for {key}")
        entry = {}
        if key[0] != "simple":  # noisier than the difference images, kept in the CSV only
            result.setdefault(key[3], {})[" ".join(key[:3])] = entry
        for signal in ("short", "main"):
            d, e = combine(subset, signal)
            c = np.array([float(r["_".join((*key, signal))]) for r in controls])
            if not np.isfinite(c).all():
                raise ValueError(f"Invalid control depths for {key}")
            depth[(*key, signal)], null[(*key, signal)] = d, c
            entry[signal] = dict(
                depth_white_ppm=np.round([d, e], 1).tolist(),
                positive_sectors=sum(float(r[signal]) > 0 for r in subset),
                control_mean_std_ppm=np.round([c.mean(), c.std()], 1).tolist(),
                controls_at_least_as_deep=int((c >= d).sum()),
            )
    # Differences between reductions, compared with the same differences at the control phases.
    qlp, spoc, own = ("qlp", "tica", "2.5"), ("spoc2min", "spoc", "0.0"), ("difference", "tica", "2.5")
    pairs = [(spoc, qlp), (("tess-spoc", "spoc", "0.0"), qlp), (("qlp", "tica", "1.75"), qlp),
             (("difference", "tica", "1.0"), qlp), (("difference", "tica", "1.75"), qlp), (own, qlp), (own, spoc)]
    gaps = {}
    for kind in ("bw05", "pw_bw03"):
        for left, right in pairs:
            a, b = (*left, kind, "short"), (*right, kind, "short")
            gap, spread = depth[a] - depth[b], null[a] - null[b]
            gaps.setdefault(kind, {})[f"{' '.join(left)} - {' '.join(right)}"] = dict(
                gap_ppm=round(gap, 1),
                control_mean_std_ppm=np.round([spread.mean(), spread.std()], 1).tolist(),
                standardized=round((gap - spread.mean()) / spread.std(), 2),
                controls_at_least_as_far=int((abs(spread - spread.mean()) >= abs(gap - spread.mean())).sum()),
            )
    return {"depths": result, "differences": gaps}


def primary_snr():
    """SNR of the 3.96-d signal as defined by Giacalone et al. (2021, Eq. 17)."""
    rows = read("../pix/cdpp.csv")
    count = np.array([int(r["transits"]) for r in rows])
    cdpp = np.sqrt(np.average(np.array([float(r["cdpp2_0_ppm"]) for r in rows]) ** 2, weights=count))
    signif = json.loads((DATA.parent / "fit/signif_2min_pw_bw03_ffionly_v2.json").read_text())
    depth, white, _ = signif["main"]["all"]
    return dict(transits=int(count.sum()), rms_cdpp2_0_ppm=round(cdpp, 1),
                snr=round(1e6 * depth / cdpp * np.sqrt(count.sum()), 2), depth_over_white=round(depth / white, 2))


if __name__ == "__main__":
    short = photometry()
    print(
        json.dumps(
            {
                "short": short,
                "short_centroids": centroids(
                    "prf375.csv", short["all"]["qlp_depth_white_ppm"][0]
                ),
                "short_S27-39": apertures(),
                "tic199547573_centroids": centroids("prf199.csv", 503.359),
                "tic199547573_model": field(),
                "primary_snr": primary_snr(),
            },
            indent=2,
            allow_nan=False,
        )
    )
