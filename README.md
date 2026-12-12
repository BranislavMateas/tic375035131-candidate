# TIC 375035131: A 3.96-Day Transiting Planet Candidate Around the Apparently Young M4 Dwarf

Analysis code, derived data products, posterior samples, and manuscript sources accompanying:

> **A 3.96-Day Transiting Planet Candidate Around the Apparently Young M4 Dwarf TIC 375035131**  
> Branislav Mateáš (Masaryk University)

**Note:** TIC 375035131 b is reported strictly as a **planet candidate**, not a confirmed or statistically validated planet. High-resolution imaging, optical spectroscopy, and ground-based multi-band transit photometry are required to confirm its planetary nature and host age.

## Repository Structure

- `paper/` — LaTeX manuscript (`main.tex`), NASA ADS BibTeX bibliography (`refs.bib`), compilation script (`build.sh`), and publication figures (`figures/*.pdf`).
- `scripts/` — Python analysis scripts:
  - `scripts/search/` — TESS-SPOC FFI BLS search, vetting funnel, TOI-700 blind validation, and weaker signals (`TIC 199547573`, `TIC 382098683`).
  - `scripts/star/` — Gaia DR3 CMD, stellar luminosity/radius/mass/density (BHAC15), BANYAN $\Sigma$ kinematics & local calibration, SPOC 2-min rotation and flare rates.
  - `scripts/fit/` — Light-curve detrending (`pw_bw03`, `pw_bw05`, `bw05`, GP), collision-free empirical-null detection significance, ephemeris fitted to FFI fluxes, retrospective checks in Sectors 87–98, `batman` + `emcee` transit modeling, grazing degeneracy check, and injection–recovery.
  - `scripts/oos/` — Unmasked fixed-timing retrospective test (20,000 trials over $P' \in [3, 5]$\,d) and the same test for the sub-threshold 1.261-d and 14.7-d BLS peaks.
  - `scripts/qlp/` — QLP 39-sector independent reduction and Sectors 87–98 recurrence check.
  - `scripts/pix/` — Sky-frame in-transit centroid shifts with `TESS_PRF` scene modeling, stacked 32-sector FFI difference images, and `TRICERATOPS` false-positive probability runs (TIC and young-star sensitivity tests).
  - `scripts/weakeph/` — Ephemeris refinement for the two weaker signals.
- `data/` — Derived data products (all raw TESS and Gaia data are public at MAST and the Gaia Archive):
  - `data/fit/lc_2min_pw_bw03_ffionly.npz`, `data/fit/lc_ffi_pw_bw03_ffionly.npz` — Primary detrended SPOC 2-min (41 sectors) and TESS-SPOC FFI (32 sectors) light curves.
  - `data/fit/post_2min_pw_bw03_all_null_ng.npz` — Converged MCMC posterior samples conditional on non-grazing geometry ($b < 1 - k$).
  - `data/fit/fit_*.json`, `signif_*_v2.json`, `oos_pw_bw03_*.json`, `injrec_summary.json` — Fitted parameters, empirical-null statistics, recurrence tests, and injection–recovery results.
  - `data/pix/` — Per-sector centroid shifts, neighbour hypothesis tests, sensitivity grid, difference-image summary, and TRICERATOPS runs.
  - `data/star/` — Per-sector rotation periods/amplitudes, flare catalogue, BANYAN $\Sigma$ calibration and RV grid, TESS GI programme list.
  - `data/search/`, `data/qlp/`, `data/oos/`, `data/weakeph/` — Vetting funnel, TOI-700 recovery, QLP and random-ephemeris logs, weaker-signal ephemerides.

## Key Ephemeris (Non-Grazing Conditional Fit)

- $P = 3.9620626^{+0.0000097}_{-0.0000091}$\,d
- $T_0 = 2459560.94480^{+0.00232}_{-0.00212}$\,BJD$_{\rm TDB}$
- $T_{14} = 2.32^{+0.17}_{-0.13}$\,h, $k = R_p/R_\star = 0.0335^{+0.0025}_{-0.0021}$ ($R_p = 1.79^{+0.23}_{-0.21}\,R_\oplus$ for $R_\star = 0.49 \pm 0.05\,R_\odot$)

## Software Requirements

Python 3.12 with `numpy`, `scipy`, `pandas`, `matplotlib`, `astropy`, `astroquery`, `lightkurve`, `wotan`, `numba`, `batman-package`, `emcee`, `corner`, `celerite2`, `banyan_sigma`, `tess-prf`, and `triceratops`. Some historical survey and stellar-analysis scripts still refer to local paths. The timing checks below run from the repository root. The numbered fit shell scripts record individual stages of the original analysis.

## Reproducing the timing checks

The discovery BLS period, epoch and duration come from the first peak for TIC 375035131 in [the search table](data/search/funnel_cands_with_flags.csv). None of the nine later sectors entered that search. The analysis choices evolved after inspection of the later data, so the recurrence tests are retrospective.

The historical filename suffix `search` denotes a mask based on a preliminary **all-sector two-minute** refinement. The suffix `ffionly` identifies timing fitted to Sectors 1–69 FFI fluxes with that initial mask. The 2.27 h duration also comes from an all-sector fit. Only the unmasked `--bls` check below takes all three timing inputs directly from discovery.

For the following Python checks we tested Python 3.13 with NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, wotan 2.1.1, numba 0.68.1, batman-package 2.5.3, emcee 3.1.6 and setuptools 80.10.2.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export TIC_FIT_OUT="$PWD/local/fit"
python scripts/fit/test_timing.py -v
python scripts/fit/eph_ffi.py --replay
cp data/fit/{lc_2min_pw_bw03_ffionly.npz,signif_2min_pw_bw03_ffionly.json,eph_ffionly.json} local/fit/
python scripts/fit/alt_models.py local/fit/alt_models.json
```

These commands use the archived light curves, seasonal noise factors, Claret coefficients and 920 retained draws in `data/fit/`. `alt_models.py` compares the planet model with grazing and eclipsing-binary alternatives (about 10 minutes). Replay checks the draws against the original FFI timing model, recomputes summaries and repeats 300 epoch resamplings (seeds 1000–1299). The adopted timing uncertainties come from MCMC. The bootstrap is diagnostic. For a fresh 40-walker FFI chain with up to 40,000 steps, run `TIC_FIT_OUT="$PWD/local/fresh" python scripts/fit/eph_ffi.py pw_bw03`. A fresh chain can differ from the archived draws.

To repeat the raw-data checks, set `TIC_RAW` to a directory containing `spoc2min/` with the original SPOC two-minute light-curve FITS files from MAST. The seed refinement uses all 41 sectors. The four recurrence runs need only Sectors 87, 89, 90 and 93–98.

```bash
export TIC_RAW="$PWD/local/discovery_2026-12-09/data"
python scripts/fit/refine_seed.py
python scripts/oos/oos_random_ephem.py "$TIC_RAW/spoc2min" local/oos --bls
python scripts/oos/oos_random_ephem.py "$TIC_RAW/spoc2min" local/oos 3.962035 2160.77567 2.27 pw_bw03
python scripts/oos/oos_random_ephem.py "$TIC_RAW/spoc2min" local/oos 3.962035 2160.77567 2.27 bw05
python scripts/oos/second_peak.py "$TIC_RAW/spoc2min" local/oos/second_peak.json
```

Compare with [the recurrence results](data/oos/SUMMARY.md). Run `bash paper/build.sh` with pdfLaTeX, BibTeX, AASTeX 7.0.1 and Poppler installed to rebuild `paper/main.pdf` and verify a clean compilation of `local/arxiv_submission.tar.gz`.

## Other surveys and catalogue checks

[Data, queries and methods](data/external/README.md) cover Gaia DR4, NEOWISE, AllWISE, SkyMapper, the PLATO footprint and Guest Observer table, January 2027 windows at Siding Spring and the public catalogue cross-checks. The archived TESS ephemeris and BANYAN membership estimates are unchanged. The Gaia velocity is a consistency check with a substantial outlier score. The independent infrared photometry cannot resolve a transit of the TESS depth.

Run `python scripts/external/check.py` with NumPy, Astropy and astropy-healpix to recompute [the comparison](data/external/results.json) offline. The ExoFOP and NASA catalogue counts are dated snapshots. Third-party archive extracts retain their original terms.

## AI Use Disclosure

The data analysis, code, and initial manuscript drafting were carried out with Claude (Anthropic), with manuscript completion and interim review assistance from Gemini (Google). Codex/GPT (OpenAI) assisted with review, code corrections, numerical checks, archival comparisons and manuscript revisions. Claude also carried out a pre-submission review with numerical checks and the resulting corrections. All of this work was done under the author’s direction.

## License

Code is released under the MIT License. Derived data tables and figures are released under CC-BY-4.0. The Claret (2017) coefficients retain their [VizieR catalogue terms](https://cds.unistra.fr/vizier-org/licences_vizier.html).
