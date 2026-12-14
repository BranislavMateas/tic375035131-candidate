"""Compare H alpha, Li I and Na I of TIC 375035131 with other M4 dwarfs in SDSS DR20 BOSS spectra.

python sdss_lines.py select STARS.csv VISITS.csv SEQUENCE.csv SAMPLE.csv   needs BANYAN Sigma
python sdss_lines.py measure SAMPLE.csv SPECTRA OUTPUT

STARS and VISITS are the answers to the two queries in data/external/README.md. SEQUENCE is the Pecaut &
Mamajek dwarf sequence (columns Bp-Rp and M_G). SPECTRA holds the single-visit "lite" files listed in SAMPLE.
The archived data/external/sdss_lines.csv also works as SAMPLE. It fixes the random draw of the field stars.
"""

import sys
from pathlib import Path

import numpy as np

SOURCE = 5477414712199334016
LIGHT = 299792.458
# Rest wavelengths in vacuum on the native BOSS step. Each line has an integration window and two side windows.
GRID = 10 ** np.arange(np.log10(6450), np.log10(8300), 1e-4)
LINES = {"ha": ((6557.6, 6571.6), ((6530, 6553), (6576, 6596))),
         "li": ((6706.0, 6713.4), ((6694, 6705), (6713.5, 6716.5))),
         "na": ((8180, 8201), ((8160, 8176), (8205, 8220)))}
# Published ages in Myr (Gagne et al. 2018, Table 1).
GROUPS = {"LCC": "LCC", "UCL": "UCL", "UCRA": "UCL", "ABDMG": "100-200", "CARN": "100-200",
          **dict.fromkeys(("CAR", "COL", "THA", "IC2602", "PL8", "OCT"), "30-60")}


def equivalent_width(wave, flux, name):
    """Absorption strength in Angstrom below a straight line between two side windows. One spectrum per row."""
    (low, high), sides = LINES[name]
    flux = np.atleast_2d(flux)
    parts = [(wave > a) & (wave < b) & np.isfinite(flux[0]) for a, b in sides]
    line = (wave > low) & (wave < high)
    (blue, red), (first, last) = (wave[k].mean() for k in parts), (np.median(flux[:, k], axis=1)[:, None] for k in parts)
    level = first + (last - first) * (wave[line] - blue) / (red - blue)
    width = ((1 - flux[:, line] / level) * np.gradient(wave)[line]).sum(axis=1)
    return width if len(width) > 1 else float(width[0])


def select(stars, visits, sequence, output):
    """Classify the stars by kinematics and choose the comparison samples."""
    import banyan_sigma
    import pandas as pd
    from astropy.table import Table

    d = pd.read_csv(stars, comment="#")
    d = d[(d.e_pmra > 0) & (d.e_pmde > 0) & (d.v_rad.abs() < 300) & (d.e_v_rad > 0)]
    d = d.drop_duplicates("gaia_dr3_source_id").reset_index(drop=True)
    models = Path(banyan_sigma.__file__).parent / "data/as_bsigma_paper/banyan_sigma_parameters.fits"
    p = []
    for k in range(0, len(d), 1000):
        s = d.iloc[k:k + 1000].reset_index(drop=True)
        # 4.1 km/s is the median offset of these stars from Gaia.
        p.append(banyan_sigma.membership_probability(
            stars_data=pd.DataFrame(dict(RA=s.ra, DEC=s.dec, PMRA=s.pmra, PMDEC=s.pmde, EPMRA=s.e_pmra, EPMDEC=s.e_pmde,
                                         PLX=s.plx, EPLX=s.e_plx, RV=s.v_rad - 4.1, ERV=np.maximum(s.e_v_rad, 3.0))),
            use_plx=True, use_rv=True, custom_models=Table.read(models))["ALL"])
    p = pd.concat(p).reset_index(drop=True)
    d["p_field"], others = p["FIELD"], p.drop(columns="FIELD")
    d["p_group"], d["group"] = others.max(axis=1), others.idxmax(axis=1)
    d["bp_rp"] = d.bp_mag - d.rp_mag
    table = pd.read_csv(sequence)
    d["height_mag"] = np.interp(d.bp_rp, table["Bp-Rp"], table["M_G"]) - (d.g_mag + 5 * np.log10(d.plx / 100))
    own = d.gaia_dr3_source_id == SOURCE
    good = d.bp_rp.between(2.7, 3.1) & d.snr.between(28, 120) & ~own
    field = good & (d.p_field > 0.99)
    random = d[field].sample(600, random_state=11)
    near = (d.bp_rp - d.bp_rp[own].iloc[0]).abs() < 0.1
    member = d[good & (d.p_group > 0.9) & d.group.isin(GROUPS)]
    s = pd.concat([d[own].assign(sample="target"), member.assign(sample=member.group.map(GROUPS)),
                   random.assign(sample="field"),
                   d[field & near & (d.height_mag > 0.4) & ~d.index.isin(random.index)].assign(sample="field_high")])
    v = pd.read_csv(visits, comment="#").sort_values("snr").drop_duplicates("sdss_id", keep="last")
    s = s.drop(columns="snr").merge(v, on="sdss_id")
    s.rename(columns=dict(plx="parallax", v_rad="rv_kms"))[[
        "gaia_dr3_source_id", "sdss_id", "sample", "group", "p_field", "p_group", "bp_rp", "height_mag", "parallax",
        "rv_kms", "fieldid", "mjd", "spec_file", "snr"]].round(
            dict(p_field=5, p_group=5, bp_rp=4, height_mag=3, parallax=3, rv_kms=2, snr=2)).to_csv(output, index=False)


def load(path, velocity):
    """Flux and error on GRID, and a function that returns noisy copies of the spectrum."""
    from astropy.io import fits

    d = fits.getdata(path, 1)
    wave, keep = 10 ** d["LOGLAM"].astype(float) / (1 + velocity / LIGHT), d["IVAR"] > 0
    gap = np.interp(GRID, wave, keep.astype(float)) < 0.99
    wave, flux, error = wave[keep], d["FLUX"][keep].astype(float), 1 / np.sqrt(d["IVAR"][keep].astype(float))
    right = np.clip(np.searchsorted(wave, GRID), 1, len(wave) - 1)
    share = (GRID - wave[right - 1]) / (wave[right] - wave[right - 1])

    def resample(pixels):
        out = pixels[..., right - 1] * (1 - share) + pixels[..., right] * share
        out[..., gap] = np.nan
        return out

    def copies(number, seed):
        # Independent pixel noise passes through the resampling and the two continuum medians.
        rng = np.random.default_rng(seed)
        for start in range(0, number, 400):
            noise = rng.standard_normal((min(number - start, 400), len(flux)), dtype=np.float32)
            yield resample(flux + error * noise)

    # Marginal errors only. Adjacent grid points may share a native pixel.
    sigma = np.hypot((1 - share) * error[right - 1], share * error[right])
    sigma[gap] = np.nan
    return resample(flux), sigma, copies


def measure(sample, folder, output):
    """Measure all stars. Lithium uses the ratio to the median field star of the same colour."""
    import pandas as pd

    Path(output).mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(sample)
    flux, error, copies = zip(*(load(Path(folder) / r.spec_file, r.rv_kms) for r in s.itertuples()))
    flux, error = np.array(flux), np.array(error)
    region = (GRID > 6685) & (GRID < 6717)
    level = np.nanmedian(flux[:, region], axis=1)[:, None]
    flux, error = flux / level, error / level
    field, colour, rows = (s["sample"] == "field").to_numpy(), s.bp_rp.to_numpy(), []
    for k in range(len(s)):
        use = field & (np.abs(colour - colour[k]) < 0.06)
        use[k] = False
        template = np.nanmedian(flux[use], axis=0)
        row, widths = [], {name: [] for name in LINES}
        for noisy in copies[k](20000 if s["sample"][k] == "target" else 400, int(s.sdss_id[k])):
            for name in LINES:
                scale = template if name == "li" else 1
                widths[name].append(equivalent_width(GRID, noisy / scale, name))
        for name in LINES:
            scale = template if name == "li" else 1
            row += equivalent_width(GRID, flux[k] / scale, name), np.concatenate(widths[name]).std()
        rows.append(row)
        if s["sample"][k] == "target":
            young = (s["sample"] == "LCC").to_numpy() & (np.abs(colour - colour[k]) < 0.1)
            spectrum = np.c_[GRID, flux[k], error[k], template, np.nanmedian(flux[young], axis=0)]
    s[[f"{name}{end}" for name in LINES for end in ("", "_err")]] = np.round(rows, 3)
    s.to_csv(Path(output) / "sdss_lines.csv", index=False)
    np.savetxt(Path(output) / "sdss_375035131.csv", spectrum, "%.3f,%.5f,%.5f,%.5f,%.5f",
               header="rest_vacuum_A,flux,error,field_median,lcc_median", comments="")


if __name__ == "__main__":
    {"select": select, "measure": measure}[sys.argv[1]](*sys.argv[2:])
