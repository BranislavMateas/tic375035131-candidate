"""Recompute the 12–13 December 2026 archival checks offline. Print JSON to stdout."""
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path

import astropy.units as u
import astropy_healpix as hp
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

from sdss_lines import LINES, equivalent_width

DATA = Path(__file__).resolve().parents[2] / "data"
EXT = DATA / "external"
SOURCE = "5477414712199334016"
STAR = SkyCoord(99.647286, -62.560481, unit="deg")
P, T0, DURATION = 3.9620626, 2459560.94480, 2.32  # days, BJD TDB, hours
GEO = EarthLocation.from_geocentric(0, 0, 0, unit="m")
SSO = EarthLocation.from_geodetic(149.07, -31.27, 1165)
iers.conf.auto_download = False
iers.conf.auto_max_age = None


def epoch_velocities(tic, source_id, rv):
    """Distinguish the DR4 scatter sample from the stricter single-visit validity flags."""
    rows = read(f"dr4_epochs_{tic}")
    if {r["source_id"] for r in rows} != {str(source_id)} or len(set(r["transit_id"] for r in rows)) != len(rows):
        raise ValueError("Unexpected Gaia source or duplicate visit")
    values = [r for r in rows if r["radial_velocity"]]
    kept = [r for r in values if int(r["outlier_status"]) == 0]
    valid = [r for r in values if r["rv_validity_flag"] == "True"]
    if len(values) != int(rv["rv_nb_transits"]) or len(kept) != int(rv["rv_nb_stat_transits_robust"]):
        raise ValueError("Gaia visit counts disagree with catalogue")
    np.testing.assert_allclose(np.std(column(kept, "radial_velocity"), ddof=1), float(rv["rv_std_dev_robust"]), rtol=1e-6)
    result = dict(rows=len(rows), measured=len(values), scatter_sample=len(kept), valid=len(valid))
    if tic == 199547573:
        # Already barycentric. Convert TCB to the TDB scale of the photometric ephemeris.
        t = Time(2455197.5 + column(valid, "obs_time_rv"), format="jd", scale="tcb").tdb.jd
        v, err = (column(valid, k) for k in ("radial_velocity", "radial_velocity_error"))
        for label, period in (("P", 2.643446), ("2P", 5.286892)):
            # Circular orbit, free intercept, signed amplitude to allow either eclipse parity.
            basis = -np.sin(2 * np.pi * (t - 2459813.5540) / period)
            x = np.column_stack((np.ones_like(t), basis)) / err[:, None]
            coef = np.linalg.lstsq(x, v / err, rcond=None)[0]
            scale = np.sum((v / err - x @ coef) ** 2) / (len(t) - 2)
            se = np.sqrt(np.linalg.inv(x.T @ x)[1, 1] * scale)
            result[label] = dict(signed_amplitude_kms=round(float(coef[1]), 3),
                                 scaled_error_kms=round(float(se), 3), reduced_chi2=round(float(scale), 2))
    return result


def other_star():
    """Gaia DR4 context for TIC 199547573 and predicted TESS coverage of both stars."""
    d = json.loads((EXT / "dr4_199547573.json").read_text())
    source, = d["gaiadr4.gaia_source"]
    flags, = d["gaiadr4.all_source_flags"]
    rv, = d["gaiadr4.all_source_rvs"]
    if {r["source_id"] for r in (source, flags, rv)} != {1642082309271554688}:
        raise ValueError("Unexpected Gaia source for TIC 199547573")
    if source["radial_velocity"] != rv["radial_velocity_single"]:
        raise ValueError("Inconsistent Gaia velocities")
    motion = np.hypot(source["pmra"], source["pmdec"])
    plan = json.loads((EXT / "tess_point.json").read_text())
    future = {k: [s for s in v if s > 98] for k, v in plan["targets"].items()}
    return {"TIC_199547573": dict(
                rv_kms=round(source["radial_velocity"], 2), rv_error_kms=round(source["radial_velocity_error"], 2),
                rv_transits=rv["rv_nb_transits"], ruwe=round(source["ruwe"], 3), sea_env_flag=flags["sea_env_flag"],
                epochs=epoch_velocities(199547573, source["source_id"], rv),
                tangential_kms=round(4.74047 * motion / source["parallax"], 1),
                last_past_sector=max(s for s in plan["targets"]["199547573"] if s <= 98)),
            "future_TESS_sectors": {**future, "table_ends": plan["last_sector_in_table"]}}


def read(name):
    with (EXT / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def column(rows, key):
    return np.array([float(row[key]) for row in rows])


def bjd(mjd, site=GEO):
    times = Time(mjd, format="mjd", scale="utc", location=site)
    return (times.tdb + times.light_travel_time(STAR)).jd


def phase(times):
    cycles = np.rint((times - T0) / P).astype(int)
    return cycles, (times - T0 - cycles * P) * 24


def posterior_counts(times, post):
    # Evaluate P, T0 and duration jointly, retaining correlations and using BTJD.
    counts = []
    for sl in np.array_split(np.arange(len(post["P"])), 64):
        p = post["P"][sl, None]
        delta = (times - 2457000) - post["T0"][sl, None]
        offsets = delta - np.rint(delta / p) * p
        counts.extend((np.abs(offsets) * 48 < post["T14_h"][sl, None]).sum(axis=1))
    return np.percentile(counts, [16, 50, 84]).tolist()


def photometry(times, rows, duration):
    cycles, dt = phase(times)
    groups = np.cumsum(np.r_[False, np.diff(times) > 15])
    mag = np.column_stack([column(rows, k) for k in ("w1mpro", "w2mpro")])
    deficits = []
    for j in range(40):
        inside = np.abs((dt - j * P * 24 / 40 + 12 * P) % (24 * P) - 12 * P) < duration / 2
        if j == 0:
            result = dict(kept=len(times), inside=int(inside.sum()), cycles=len(set(cycles[inside])))
        residual = []
        for g in np.unique(groups[inside]):
            same = groups == g
            baseline = mag[same & ~inside]
            if not len(baseline):
                raise ValueError("No reference points in visit")
            residual.extend(mag[same & inside] - np.median(baseline, axis=0))
        deficits.append(1e6 * np.mean(1 - 10 ** (-0.4 * np.array(residual)), axis=0))
    ctrl = np.array(deficits[1:])
    mad = np.median(np.abs(ctrl - np.median(ctrl, axis=0)), axis=0) * 1.4826
    for i, band in enumerate(("W1", "W2")):
        result[band] = dict(depth_ppm=round(deficits[0][i]), control_mad_scaled_ppm=round(mad[i]))
    return result


def archives(post):
    raw = sorted(read("neowise"), key=lambda r: float(r["mjd"]))
    assert len(set(column(raw, "mjd"))) == len(raw)
    assert max(column(raw, "dist")) <= 2.5
    good = [r for r in raw if float(r["qual_frame"]) > 0 and r["cc_flags"] == "0000"
            and r["ph_qual"] == "AA" and r["moon_masked"] == "00" and float(r["saa_sep"]) > 5]
    strict = [r for r in good if r["nb"] == "1" and r["w1frtr"] == r["w2frtr"] == "0000"]

    def corrected(rows):
        mjd = column(rows, "mjd")
        return bjd(mjd - np.where(mjd < 57196.47882488, 1.57, 0.57) / 86400)

    times = corrected(good)
    neo = {str(h): photometry(times, good, h) for h in (1.82, DURATION, 3.1)}
    neo.update(raw=len(raw), strict=photometry(corrected(strict), strict, DURATION),
               count_p16_50_84=posterior_counts(times, post))
    # Catalogued MJD without the small IRSA clock correction, as in the initial check.
    neo["uncorrected"] = photometry(bjd(column(good, "mjd")), good, DURATION)
    wise = read("wise")
    wi = bjd(column(wise, "mjd"))
    ident, = read("skyid")
    sky = read("sky")
    assert ident["gaia_dr3_id1"] == SOURCE and all(r["object_id"] == ident["object_id"] for r in sky)
    sk = bjd(column(sky, "date") + column(sky, "exp_time") / 172800, SSO)
    result = {"NEOWISE": neo}
    for name, times in (("AllWISE", wi), ("SkyMapper", sk)):
        _, dt = phase(times)
        result[name] = dict(raw=len(dt), inside=int(sum(abs(dt) < DURATION / 2)),
                            closest_h=round(float(min(abs(dt))), 3),
                            count_p16_50_84=posterior_counts(times, post))
    return result


def catalogs():
    gaia, = read("gaia_source")
    rv, = read("all_source_rvs")
    flags, = read("all_source_flags")
    rot, = read("vari_rotation_modulation")
    assert all(r["source_id"] == SOURCE for r in [gaia, rv, flags, rot, *read("vari_classifier_result")])
    dr3 = next(r for r in read("../pix/gaia_dr3_180as") if r["source_id"] == SOURCE)
    # First-order tangent-plane motion from J2016.0 to J2017.5.
    position = SkyCoord(float(dr3["ra"]), float(dr3["dec"]), unit="deg")
    years = float(gaia["ref_epoch"]) - float(dr3["ref_epoch"])
    expected = position.spherical_offsets_by(float(dr3["pmra"]) * years * u.mas,
                                             float(dr3["pmdec"]) * years * u.mas)
    sep = expected.separation(SkyCoord(float(gaia["ra"]), float(gaia["dec"]), unit="deg")).mas
    assert sep < 10 and rv["radial_velocity_single_is_valid"] == "true"
    v, e = float(gaia["radial_velocity"]), float(gaia["radial_velocity_error"])
    assert v == float(rv["radial_velocity_single"]) and e == float(rv["radial_velocity_single_error"])
    extra = json.loads((EXT / "dr4_environment.json").read_text())
    astrometry, = extra["gaiadr4.all_source_astrometry"]
    source, = extra["gaiadr4.gaia_source"]
    environment, = extra["gaiadr4.all_source_flags"]
    group, = extra["gaiadr4.gbms"]
    if any(str(row["source_id"]) != SOURCE for row in (astrometry, source, environment, group)):
        raise ValueError("Gaia supplement contains a different source")
    for row in astrometry, source:
        if (row["ruwe"] != float(gaia["ruwe"]) or
                row["astrometric_matched_transits"] != int(gaia["astrometric_matched_transits"])):
            raise ValueError("Inconsistent Gaia astrometry")
    if not astrometry["sea_env_flag"] == environment["sea_env_flag"] == int(flags["sea_env_flag"]):
        raise ValueError("Inconsistent Gaia environment flags")
    if not 0 <= group["banyan_best_group_prob"] <= 1:
        raise ValueError("Invalid Gaia group score")
    gaia_check = dict(offset_mas=round(float(sep), 3), ruwe=float(gaia["ruwe"]),
                      astrometric_matched_transits=source["astrometric_matched_transits"],
                      sea_env_flag=environment["sea_env_flag"],
                      banyan_best_hyp=group["banyan_best_hyp"],
                      banyan_best_group_prob=group["banyan_best_group_prob"],
                      variability=flags["phot_variable_best_class"], valid_rotation_segments=int(rot["num_valid_segments"]),
                      rv_kms=v, rv_error_kms=e, rv_transits=int(rv["rv_nb_transits"]),
                      rv_outlier_score=float(rv["rv_single_outlier_probability"]),
                      has_systemic_rv=rv["has_systemic_rv"] == "true",
                      nominal_residuals=[round(float(abs(v - p) / np.hypot(e, s)), 3)
                                         for p, s in [(21.5, 1.2), (24.7, 0.7)]])
    tce = read("tce")
    assert all(r["ticid"] == "375035131" for r in tce)
    ratios = np.array([1, 2, 3, 4, 5, 1/2, 1/3, 1/4, 1/5, 3/2, 2/3])

    def matches(period):
        return int((abs(column(tce, "tce_period")[:, None] / (period * ratios) - 1) < 0.01).any(axis=1).sum())

    weak = json.loads((DATA / "search/tic375035131_peaks.json").read_text())["peaks"][1]["P"]
    # Numerical comparison only. The catalogue label and the replay differ in interpretation.
    young = json.loads((EXT / "banyan_dr4.json").read_text())
    if abs(young["total_young"] - group["banyan_best_group_prob"]) > 1e-5:
        raise ValueError("BANYAN replay disagrees with the Gaia catalogue")
    if not np.isclose(young["total_young"] + young["field"], 1, atol=2e-8):
        raise ValueError("BANYAN probabilities do not sum to one")
    gaia_check["banyan_replay"] = {"total_young": young["total_young"], "CPL8": young["hypotheses"]["CPL8"]}
    scatter = read("dr4_rv_scatter")
    gaia_check["epochs"] = epoch_velocities(375035131, SOURCE, rv)
    own, = (float(r["rv_std_dev_robust"]) for r in scatter if r["source_id"] == SOURCE)
    assert own == float(rv["rv_std_dev_robust"]) and len({r["source_id"] for r in scatter}) == len(scatter)
    above = int((column(scatter, "rv_std_dev_robust") >= own).sum())
    gaia_check["rv_scatter"] = dict(kms=round(own, 3), comparison_stars=len(scatter), at_least=above,
                                    fraction=round(above / len(scatter), 4))
    return {"Gaia_DR4": gaia_check,
            "TCE": {"total": len(tce), "matching": matches(P), "matching_1.261d": matches(weak)},
            "Gaia_candidate_rows": len(read("gaia_exoplanet_candidates")),
            "Gaia_transit_rows": len(read("vari_planetary_transit"))}


def robust(x):
    return 1.4826 * float(np.median(np.abs(x - np.median(x))))


def companion_limit(times, change, period, epoch, mass, eccentricity, angles):
    """Largest companion in Jupiter masses that hides a velocity change between two times. None means that a star of equal mass fits.

    The eclipse is at the epoch. ANGLES are the allowed arguments of periastron of the star in degrees.
    """
    worst = 0
    for angle in np.radians(angles):
        # True anomaly at mid-eclipse, then Kepler's equation for both visits.
        half = np.arctan2(np.sqrt(1 - eccentricity) * np.sin((np.pi / 2 - angle) / 2),
                          np.sqrt(1 + eccentricity) * np.cos((np.pi / 2 - angle) / 2))
        mean = 2 * half - eccentricity * np.sin(2 * half) + 2 * np.pi * (times - epoch) / period
        anomaly = mean.copy()
        for _ in range(100):
            anomaly -= (anomaly - eccentricity * np.sin(anomaly) - mean) / (1 - eccentricity * np.cos(anomaly))
        true = 2 * np.arctan2(np.sqrt(1 + eccentricity) * np.sin(anomaly / 2), np.sqrt(1 - eccentricity) * np.cos(anomaly / 2))
        swing = abs(np.diff(np.cos(angle + true))[0])
        companion = 0.01
        for _ in range(200):
            companion = min(change / max(swing, 1e-9) * np.sqrt(1 - eccentricity**2) / 212.9
                            * period ** (1 / 3) * (mass + companion) ** (2 / 3), 10)
        worst = max(worst, companion * 1047.57)
    return round(float(worst), 1) if worst < mass * 1047.57 else None


def sdss(gaia):
    """Archival SDSS DR20 spectra: line strengths, calibrated velocity and an orbit limit for TIC 199547573."""
    facts = json.loads((EXT / "sdss_dr20.json").read_text())
    own, visits = facts["TIC_375035131"], facts["TIC_199547573"]["mwm_apogee_allvisit"]
    rows = [r for r in read("sdss_lines") if all(r[k] for k in LINES)]  # gaps leave empty fields
    star, = (r for r in rows if r["sample"] == "target")
    if star["gaia_dr3_source_id"] != SOURCE or len({r["gaia_dr3_source_id"] for r in rows}) != len(rows):
        raise ValueError("Unexpected stars in the SDSS table")
    # Repeat the measurement of the target with its archived spectrum.
    table = read("sdss_375035131")
    wave, flux, template = (column(table, k) for k in ("rest_vacuum_A", "flux", "field_median"))
    error = column(table, "error")
    if not np.array_equal(np.isnan(flux), np.isnan(error)) or not np.all(error[np.isfinite(flux)] > 0):
        raise ValueError("Invalid spectrum errors or inconsistent gaps")
    for name in LINES:
        scale = template if name == "li" else 1
        if abs(equivalent_width(wave, flux / scale, name) - float(star[name])) > 0.002:
            raise ValueError(f"Cannot reproduce {name}")
    kind, member_of = (np.array([r[k] for r in rows]) for k in ("sample", "group"))
    colour, height, ha, li, na = (column(rows, k) for k in ("bp_rp", "height_mag", "ha", "li", "na"))
    near = abs(colour - float(star["bp_rp"])) < 0.1
    # Na I strengthens towards redder stars, so compare residuals from the clipped field relation.
    field = kind == "field"
    use = field
    for _ in range(6):
        rest = na - np.polyval(np.polyfit(colour[use], na[use], 1), colour)
        use = field & (abs(rest) < 3 * robust(rest[field]))
    own_rest, own_error = rest[kind == "target"][0], float(star["na_err"])
    weak = rest <= own_rest

    def group(mask):
        mask = mask & near
        return dict(stars=int(mask.sum()), na_A=round(float(np.median(na[mask])), 2), na_scatter_A=round(robust(rest[mask]), 2),
                    na_as_weak_as_target=int((mask & weak).sum()),
                    na_as_weak_within_error=[int((mask & (rest <= own_rest + k * own_error)).sum()) for k in (-1, 1)], li_A=round(float(np.median(li[mask])), 2),
                    li_scatter_A=round(robust(li[mask]), 2), li_above_target=int((mask & (li > float(star["li"]))).sum()),
                    li_and_na_like_target=int((mask & ~weak & (li <= float(star["li"]))).sum()),
                    ha_A=round(float(np.median(ha[mask])), 2), height_mag=round(float(np.median(height[mask])), 2))

    both = field | (kind == "field_high")
    groups = {"field": group(field), "field_below_0.5_mag": group(field & (height < 0.5)),
              "field_0.5_to_1_mag": group(both & (height > 0.5) & (height < 1)),
              "field_1_to_1.4_mag": group(both & (height > 1) & (height < 1.4)),
              **{k: group(kind == k) for k in ("LCC", "UCL", "30-60")},
              "30-60_above_0.5_mag": group((kind == "30-60") & (height > 0.5)),
              "30-60_without_Octans": group((kind == "30-60") & (member_of != "OCT"))}
    lines = {k: [float(star[k]), float(star[k + "_err"])] for k in LINES}
    lines["na_minus_field_trend_A"] = round(float(own_rest), 2)
    # One-sided Gaussian limit with the larger of the propagated error and the scatter of the field stars.
    lines["li_upper_95_A"] = round(lines["li"][0] + 1.645 * max(lines["li"][1], groups["field"]["li_scatter_A"]), 2)
    lines["weak_field_stars_above_1_mag"] = int((field & near & weak & (height > 1)).sum())
    # Velocity zero point from M4.0 dwarfs observed with the same telescope.
    same = [r for r in read("sdss_rv") if r["spectral_type"] == "M4.0"]
    shift = column(same, "sdss_rv") - column(same, "gaia_rv")
    offset, offset_error = float(np.median(shift)), 1.2533 * robust(shift) / len(shift) ** 0.5
    visit = own["mwm_boss_allvisit"]
    v = np.array([visit["xcsao_v_rad"] - offset, gaia["rv_kms"]])
    e = np.array([np.hypot(visit["xcsao_e_v_rad"], offset_error), gaia["rv_error_kms"]])
    mean, mean_error = float((v / e**2).sum() / (e**-2).sum()), float((e**-2).sum() ** -0.5)
    used = own["banyan"]["velocities_kms"]
    if not np.allclose([v[0], e[0], mean, mean_error], used["SDSS"] + used["mean"], atol=0.01):
        raise ValueError("BANYAN used different velocities")
    nearby = column(read("gaia_rv_25deg"), "radial_velocity")
    velocity = dict(offset_kms=round(offset, 2), offset_error_kms=round(offset_error, 2), offset_stars=len(same),
                    offset_scatter_kms=round(robust(shift), 2), sdss_kms=[round(float(v[0]), 2), round(float(e[0]), 2)],
                    mean_with_DR4_kms=[round(mean, 2), round(mean_error, 2)],
                    nominal_residuals=[round(float(abs(mean - p) / np.hypot(mean_error, s)), 2)
                                       for p, s in [(21.5, 1.2), (24.7, 0.7)]],
                    field_stars=len(nearby),
                    field_stars_within_error=int((abs(nearby - mean) < mean_error).sum()),
                    banyan_field_probability=own["banyan"]["field_probability"])
    # Two APOGEE visits limit a companion of TIC 199547573 (TIC mass). The first one is flagged RV_SUSPECT (bit 20).
    epoch, mass = 2459813.5540, 0.397
    place, sky = EarthLocation.from_geodetic(-105.8203, 32.7803, 2788), SkyCoord(240.7194, 65.78226, unit="deg")
    middle = Time([r["date_obs"] for r in visits], scale="utc", location=place) + [r["exptime"] / 2 for r in visits] * u.s
    times = (middle.tdb + middle.light_travel_time(sky)).jd
    rvs = np.array([[r["v_rad"], r["xcorr_v_rad"]] for r in visits])
    largest, limits = float(abs(rvs[0] - rvs[1][:, None]).max()), []
    # Equal spacing of the dips at twice the period requires periastron at 90 or 270 degrees.
    for period, angles in ((2.643446, range(0, 360, 5)), (5.286892, (90, 270))):
        limits.append(dict(period_d=period, phases=((times - epoch) / period % 1).round(3).tolist(),
                           max_companion_MJup={str(x): companion_limit(times, largest, period, epoch, mass, x, angles)
                                               for x in (0, 0.05, 0.1, 0.15)}))
    return {"SDSS": dict(
        spectral_type=own["m_dwarf_type_boss_star"]["spectral_type"], lines_A=lines,
        other_stars_selected=len(read("sdss_lines")) - 1, other_stars_with_all_lines=len(rows) - 1,
        comparison=groups, velocity=velocity,
        TIC_199547573=dict(velocities_kms=rvs.round(2).tolist(), largest_change_kms=round(largest, 2),
                           line_components=[int(r["n_components"]) for r in visits],
                           rv_suspect=[bool(r["spectrum_flags"] >> 20 & 1) for r in visits], limits=limits))}


def plato():
    moc = EXT / "lops2_footprints_moc.zip"
    assert hashlib.md5(moc.read_bytes()).hexdigest() == "e0d99c493e5c46f2e91a58eeea1c54d2"
    regions = []
    with zipfile.ZipFile(moc) as archive:
        for name in archive.namelist():
            with fits.open(io.BytesIO(archive.read(name))) as h:
                levels, indexes = hp.uniq_to_level_ipix(h[1].data["UNIQ"])
                if any(np.any(indexes[levels == level] == hp.lonlat_to_healpix(
                        STAR.ra, STAR.dec, 2 ** int(level), order="nested")) for level in np.unique(levels)):
                    regions.append(name)
    pic = read("pic")
    pos = SkyCoord(column(pic, "RAdeg"), column(pic, "DEdeg"), unit="deg")
    distance = STAR.separation(pos).arcsec
    return dict(regions=sorted(regions), same_id=any(r["StarName"] == "Gaia DR3 " + SOURCE for r in pic),
                nearest=pic[np.argmin(distance)]["StarName"], sep_arcsec=round(float(min(distance)), 3))


def site_utc(bjd_tdb, site):
    """Invert the barycentric correction at the observing site for each event."""
    centers = Time(bjd_tdb, format="jd", scale="tdb", location=site)
    mid = centers
    for _ in range(2):
        mid = (centers - mid.light_travel_time(STAR)).utc
    return mid


def windows(post):
    epochs = np.arange(466, 474)
    centers = T0 + epochs * P
    mid = site_utc(centers, SSO)
    # Nominal extrapolation only. The weaker peak has no fitted timing posterior.
    weak = json.loads((DATA / "search/tic375035131_peaks.json").read_text())["peaks"][1]
    weak_t0 = weak["t0"] + 2457000
    cycles = np.rint((centers - weak_t0) / weak["P"])
    weak_mid = site_utc(weak_t0 + cycles * weak["P"], SSO)
    separation = (weak_mid - mid).to_value(u.min)
    grid = mid[:, None] + np.arange(-150, 151) * u.min
    frame = AltAz(obstime=grid, location=SSO)
    alt = STAR.transform_to(frame).alt.deg.min(axis=1)
    sun = get_sun(grid).transform_to(frame).alt.deg.max(axis=1)
    moon = get_body("moon", mid, SSO)
    at_mid = AltAz(obstime=mid, location=SSO)
    local_moon = moon.transform_to(at_mid)
    sep = local_moon.separation(STAR.transform_to(at_mid)).deg
    solar = get_body("sun", mid, SSO)
    elongation = solar.separation(moon)
    phase_angle = np.arctan2(solar.distance * np.sin(elongation),
                             moon.distance - solar.distance * np.cos(elongation))
    illuminated = (1 + np.cos(phase_angle)) / 2
    result = []
    for i in np.flatnonzero((alt > 30) & (sun < -18)):
        n = epochs[i]
        offset = (post["T0"] + n * post["P"] - (centers[i] - 2457000)) * 1440
        result.append(dict(epoch=int(n), mid_utc=mid[i].iso, min_alt_deg=round(float(alt[i]), 1),
                           max_sun_deg=round(float(sun[i]), 1), moon_deg=round(float(sep[i]), 1),
                           moon_alt_deg=round(float(local_moon.alt.deg[i]), 1),
                           moon_illuminated_fraction=round(float(illuminated[i]), 4),
                           weak_nominal_utc=weak_mid[i].iso,
                           weak_minus_main_min=round(float(separation[i]), 1),
                           offset_min_p16_50_84=np.percentile(offset, [16, 50, 84]).round(1).tolist()))
    return result


def follow_up(post):
    """Check proposed UTC runs including asymmetric baselines. Times are not bookings."""
    binary = json.loads((DATA / "fit/alt_models.json").read_text())["binary"]["equal_binary"]
    ctio = EarthLocation.from_geodetic(-70.8065, -30.169, 2207)
    weak = json.loads((DATA / "search/tic375035131_peaks.json").read_text())["peaks"][1]
    # Resampled clock of the weaker dip (scripts/secondary/clock.py), relative to the BLS timing.
    clock = read("../secondary/clock")
    drift, shift = column(clock, "period_offset_us") / 6e7, column(clock, "shift_min")
    reference = weak["t0"] + round((2900 - weak["t0"]) / weak["P"]) * weak["P"]
    result = []
    for name, site, epoch, start, minutes in [
        ("Siding Spring", SSO, 469, "2027-01-13 12:30", 300),
        ("Siding Spring", SSO, 471, "2027-01-21 10:48", 360),
        ("Cerro Tololo", ctio, 482, "2027-03-06 00:45", 300),
        ("Cerro Tololo", ctio, 483, "2027-03-10 00:35", 300),
    ]:
        center = T0 + epoch * P
        mid = site_utc(center, site)
        # One eclipse per half orbit. This fit has a different epoch and period.
        binary_mid = site_utc(2457000 + binary["T0"] + epoch * binary["P_bin"] / 2, site)
        half_eclipse = binary["duration_h"] * 30
        zero = 2457000 + weak["t0"]
        weak_mid = site_utc(zero + round((center - zero) / weak["P"]) * weak["P"], site)
        grid = Time(start, scale="utc", location=site) + np.arange(minutes + 1) * u.min
        frame = AltAz(obstime=grid, location=site)
        offsets = (post["T0"] + epoch * post["P"] - (center - 2457000)) * 1440
        result.append(dict(
            site=name, epoch=epoch, start_utc=grid[0].iso, end_utc=grid[-1].iso, mid_utc=mid.iso,
            min_alt_deg=round(float(STAR.transform_to(frame).alt.deg.min()), 2),
            max_sun_deg=round(float(get_sun(grid).transform_to(frame).alt.deg.max()), 2),
            max_moon_deg=round(float(get_body("moon", grid, site).transform_to(frame).alt.deg.max()), 2),
            before_ingress_min=round(float((mid - grid[0]).to_value(u.min) - DURATION * 30), 1),
            after_egress_min=round(float((grid[-1] - mid).to_value(u.min) - DURATION * 30), 1),
            # Isolate the effect of a longer eclipse without assuming a shift in the midpoint.
            long_at_nominal_before_ingress_min=round(float((mid - grid[0]).to_value(u.min) - half_eclipse), 1),
            long_at_nominal_after_egress_min=round(float((grid[-1] - mid).to_value(u.min) - half_eclipse), 1),
            binary_mid_utc=binary_mid.iso,
            binary_before_ingress_min=round(float((binary_mid - grid[0]).to_value(u.min) - half_eclipse), 1),
            binary_after_egress_min=round(float((grid[-1] - binary_mid).to_value(u.min) - half_eclipse), 1),
            weak_minus_main_min=round(float((weak_mid - mid).to_value(u.min)), 1),
            weak_offset_min_p2_16_84_98=np.percentile(
                shift + round((center - 2457000 - reference) / weak["P"]) * drift, [2.5, 16, 84, 97.5]).round(1).tolist(),
            offset_min_p16_50_84=np.percentile(offsets, [16, 50, 84]).round(1).tolist()))
    return result


if __name__ == "__main__":
    with np.load(DATA / "fit/post_2min_pw_bw03_all_null_ng.npz") as z:
        post = {k: z[k] for k in ("P", "T0", "T14_h")}
    catalog = catalogs()
    results = {**catalog, **other_star(), **sdss(catalog["Gaia_DR4"]), **archives(post), "PLATO": plato(), "Siding_Spring": windows(post),
               "proposed_runs": follow_up(post)}
    print(json.dumps(results, indent=2, allow_nan=False))
