# TIC 375035131 · A 3.96-day transiting planet candidate

**Branislav Mateáš · Masaryk University**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25176943.svg)](https://doi.org/10.5281/zenodo.25176943)

[Read the paper](paper/main.pdf) · [Release v1.0](https://github.com/BranislavMateas/tic375035131-candidate/releases/tag/v1.0) · [Zenodo archive](https://doi.org/10.5281/zenodo.25176943) · [Reproduce the checks](#reproducing-the-timing-checks) · [Observing windows](data/external/README.md#possible-overlap-with-the-1261-day-signal) · [Cite this release](CITATION.cff)

A search of 1,673 small stars in TESS full-frame images found a dip of about 0.1% every 3.962 days near TIC 375035131, a rapidly rotating M4 dwarf. **The signal remains a planet candidate.** An unresolved eclipsing binary with a 7.924-day period could produce similar dips. The host looks young, but its exact age, group membership and multiplicity remain uncertain.

[![Phase-folded TESS light curves at the 3.96-day period, with transit models and residuals](paper/figures/fig_transit.png)](paper/figures/fig_transit.pdf)

*Figure 4 from the manuscript. The two-minute and full-frame measurements use overlapping TESS observations.*

## Evidence and limitations

- **Depth.** The masked two-minute light curves give 1,091 ± 125 parts per million (ppm) across 41 sectors. The [full-frame and QLP reductions](paper/main.pdf) recover a similar signal from the same telescope.
- **Recurrence.** In nine later sectors excluded from the discovery search, the original timing gives 742 ± 155 ppm (white-noise error). The comparison depths have a scatter of 197 ppm. Filtering without a transit mask can attenuate the dip. None of 20,000 restricted comparison ephemerides matched the depth. The [retrospective test](data/oos/SUMMARY.md) measures recurrence and cannot establish the probability of a planet.
- **Host star.** [An archival SDSS-V spectrum](data/external/README.md#sdss-v-spectra) shows an M4.0 star with Hα emission, no detectable lithium and weak Na I absorption. Weak Na I favours low gravity. At similar colour it occurs in 3 of 173 field-classified stars near the equal-mass binary sequence and 7 of 57 at this star’s height above the dwarf sequence. Their binary status is unknown. The SDSS and Gaia velocities are consistent with the proposed associations. Of 3,714 comparison stars, 407 (11%) fall within one standard error of the measured mean velocity. This count cannot give membership odds.
- **Source.** [Centroids and difference images](data/pix/SUMMARY.md) favour a source close to the target. For TIC parameters the primary TRICERATOPS run assigns 45% probability to nearby stars. The centroid tests disfavour them, although the strength of the evidence depends on the assumed profile and depth. Excluding them leaves a conditional false-positive probability of 4.4%. A strongly diluted binary remains possible.
- **Follow-up.** The 1.261-day feature could overlap the main event on 17 January 2027. At Siding Spring, 13 January offers darker skies and 21 January a longer baseline. A 3.67-hour eclipse at the nominal midpoint would leave just 3 minutes after egress on the 13th and 70 on the 21st. [Two March events in Chile](data/external/README.md#proposed-observing-runs) sample alternating cycles. The first goal is to localise the dip. tess-point lists no further TESS sector for this star through Sector 134.

## Additional signals

The [secondary-signal analysis](data/secondary/README.md) measures a recurring **1.261-day dip** near TIC 375035131. Its depth depends on the reduction. In Sectors 27–39 the QLP light curves show no dip (−243 ± 156 ppm, 3 of 11 sectors positive), while TESS-SPOC light curves from the same images give 528 ± 145 ppm. [Our own photometry](data/secondary/README.md#sectors-2739-with-our-own-apertures) agrees with QLP in matched time bins at equal aperture size. The SPOC–QLP difference is about 690 ppm with both filters, but it spans 4.3 control scatters with pre-whitening and 1.7 without. Smaller apertures tend to give larger depths. Noise from the brighter neighbour TIC 375035137 or the QLP processing could contribute. In the other 28 sectors all three QLP apertures show the dip at a similar depth. A third, similarly strong search peak at 14.735 days did not recur. The origin of the 1.261-day dip is open.

**TIC 199547573** remains a lower-confidence 2.643-day candidate. Centroids favour the target. A separate [exploratory model](data/secondary/README.md#tic-199547573-at-2643-days) gives a mean false-positive probability of 13.37%, including 13.23% assigned to nearby stars. That exceeds the model’s 10% threshold for a likely nearby false positive. The model omits the centroids. Resolved observations could test the seven plausible neighbours. TESS has not observed this star since Sector 85, so recurrence is untested. It is listed again in Sectors 117–132, from May 2027 (provisional). Two archival APOGEE velocities disfavour an eclipsing binary star with a circular orbit on the target itself. SDSS flags one as suspect, and at twice the period a small eccentricity removes the two-visit limit. The 45 valid Gaia velocities show no clear circular signal at either period. The 4.352-day signal near TIC 382098683 remains unclassified.

## Timing and radius under a non-grazing, single-star model

| Quantity | Estimate |
|---|---|
| Period | 3.9620626 (+0.0000097, −0.0000091) days |
| Reference midpoint | 2459560.94480 (+0.00232, −0.00212) BJD TDB |
| Duration | 2.32 (+0.17, −0.13) hours |
| Radius ratio | 0.0335 (+0.0025, −0.0021) |
| Candidate radius | 1.79 (+0.23, −0.21) Earth radii for a stellar radius of 0.49 ± 0.05 solar radii |

The [posterior samples](data/fit/post_2min_pw_bw03_all_null_ng.npz) also assume a circular orbit. See §4.3 of the paper for the grazing and eclipsing-binary solutions.

## Repository guide

| Analysis | Code | Findings and data |
|---|---|---|
| Survey and TOI-700 recovery | [Search](scripts/search/) | [Selection and vetting](data/search/SUMMARY.md) |
| Stellar properties and rotation | [Host star](scripts/star/) | [Stellar analysis](data/star/SUMMARY.md) |
| Transit parameters and alternatives | [Fitting](scripts/fit/) | [Fits and noise estimates](data/fit/SUMMARY.md) |
| Timing in later sectors | [Recurrence](scripts/oos/) | [Comparison tests](data/oos/SUMMARY.md) |
| Source localization and blends | [Pixels](scripts/pix/) | [Pixel analysis](data/pix/SUMMARY.md) |
| Alternative photometry and weaker signals | [QLP](scripts/qlp/), [timing](scripts/weakeph/) | [QLP results](data/qlp/), [weaker signals](data/weakeph/) |
| Short-period dip and TIC 199547573 field | [Secondary checks](scripts/secondary/) | [Inputs, methods and results](data/secondary/README.md) |
| SDSS spectra, other surveys and observing windows | [Offline checks and line strengths](scripts/external/) | [Sources and methods](data/external/README.md) |

## Reproducing the timing checks

Run these commands from the repository root in Bash. The [pinned environment](requirements.txt) covers the timing tests, unmasked recurrence, external catalogue checks and transit figures. It was tested on Linux with Python 3.13.5. The tests and both offline checks use the files in the release and require no archive downloads.

```bash
python3.13 -m venv local/venv
source local/venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python scripts/fit/test_timing.py -v
python scripts/fit/test_templates.py -v
python scripts/pix/test_cutouts.py -v
python scripts/secondary/test_check.py -v
python scripts/external/test_sdss.py -v
python scripts/secondary/check.py > local/secondary.json
cmp local/secondary.json data/secondary/results.json
python scripts/external/check.py > local/external.json
cmp local/external.json data/external/results.json
```

The discovery BLS period, epoch and duration come from the first peak for TIC 375035131 in [the search table](data/search/funnel_cands_with_flags.csv). None of the nine later sectors entered that search. The analysis choices evolved after inspection of the later data, so the recurrence tests are retrospective.

The historical filename suffix `search` denotes a mask based on a preliminary **all-sector two-minute** refinement. The suffix `ffionly` identifies timing fitted to Sectors 1–69 FFI fluxes with that initial mask. The 2.27 h duration also comes from an all-sector fit. Only the unmasked `--bls` check below takes all three timing inputs directly from discovery.

To replay the timing fit and compare alternative models, work in a separate output directory.

```bash
export TIC_FIT_OUT="$PWD/local/fit"
mkdir -p "$TIC_FIT_OUT"
python scripts/fit/eph_ffi.py --replay
cp data/fit/{lc_2min_pw_bw03_ffionly.npz,signif_2min_pw_bw03_ffionly.json,eph_ffionly.json} local/fit/
python scripts/fit/alt_models.py local/fit/alt_models.json
python scripts/fit/alt_models.py --binary-checks local/fit/binary_checks.json
```

These commands use the archived light curves, seasonal noise factors, Claret coefficients and 920 retained draws in `data/fit/`. `alt_models.py` compares the planet model with grazing and eclipsing-binary alternatives (about 10 minutes). The last command checks the nominal timing and two fixed binary light fractions against the [archived fits](data/fit/SUMMARY.md). Replay checks the draws against the original FFI timing model, recomputes summaries and repeats 300 epoch resamplings (seeds 1000–1299). The adopted timing uncertainties come from MCMC. The bootstrap is diagnostic. For a fresh 40-walker FFI chain with up to 40,000 steps, run `TIC_FIT_OUT="$PWD/local/fresh" python scripts/fit/eph_ffi.py pw_bw03`. A fresh chain can differ from the archived draws.

### Raw photometry and the detection table

To repeat the raw-data checks, set `TIC_RAW` to a directory containing `spoc2min/` with the original SPOC two-minute light-curve FITS files from MAST. The seed refinement uses all 41 sectors. The four recurrence runs need only Sectors 87, 89, 90 and 93–98.

```bash
export TIC_RAW="$PWD/local/discovery_2026-12-09/data"
python scripts/fit/refine_seed.py
python scripts/oos/oos_random_ephem.py "$TIC_RAW/spoc2min" local/oos --bls
python scripts/oos/oos_random_ephem.py "$TIC_RAW/spoc2min" local/oos 3.962035 2160.77567 2.27 pw_bw03
python scripts/oos/oos_random_ephem.py "$TIC_RAW/spoc2min" local/oos 3.962035 2160.77567 2.27 bw05
python scripts/oos/second_peak.py "$TIC_RAW/spoc2min" local/oos/second_peak.json
```

Compare with [the recurrence results](data/oos/SUMMARY.md). To regenerate the four v2 calibrations for Table 2, keep the same environment variables and the copy of `eph_ffionly.json` in `local/fit/`. The FFI command also needs the original binned `$TIC_RAW/lc_ffi/375035131.npz` with time, flux and sector arrays `t`, `f`, `s`. This intermediate file is external to the release. The calculations repeat the detrending and can take several hours.

```bash
for method in pw_bw03 pw_bw05 bw05
do
    python scripts/fit/signif2.py 2min "$method" ffionly 600 _v2
done
python scripts/fit/signif2.py ffi pw_bw03 ffionly 600 _v2
```

The suffix `_v2` distinguishes the 522 retained comparison windows from the older grouped masks. The transit fits still use the original seasonal noise factors. The [fit notes](data/fit/SUMMARY.md) explain the two versions.

### Figures and manuscript

```bash
mkdir -p local/plot-data local/figures
cp -R data/fit/. local/plot-data/
TIC_FIT_OUT="$PWD/local/plot-data" TIC_FIG="$PWD/local/figures" python scripts/fit/figs.py pw_bw03
```

This regenerates Figures 4, 5 and 8 separately from the publication files. `python scripts/external/fig_spectrum.py local/figures/fig_spectrum.pdf` redraws Figure 2 from archived data. Run `bash paper/build.sh` with pdfLaTeX, BibTeX, AASTeX 7.0.1 and Poppler installed to rebuild `paper/main.pdf` and verify a clean compilation of `local/arxiv_submission.tar.gz`.

### Historical pipelines

The initial survey, stellar and pixel analyses also use external files and additional packages, including pandas, astroquery, lightkurve, celerite2, BANYAN Σ, tess-prf and TRICERATOPS. The numbered shell scripts record individual stages. The public subset omits the full input survey, cached images and some intermediate catalogues. The notes in each data directory identify the original inputs and assumptions.

| Setting | Default | Contents |
|---|---|---|
| `TIC_RAW` | `local/discovery_2026-12-09/data` | Light curves, original search inputs and the FFI target list under `tce/` |
| `TIC_SEARCH_OUT` | `local/search` | Search tables, catalogues and weaker-signal products |
| `TIC_PIX_OUT` | `local/pix` | Gaia scene, PRF files, pixel results and `tric/` runs |
| `TIC_BHAC15` | `local/star/raw/dl` | BHAC15 isochrones and tracks |
| `TIC_FIT_OUT` | `data/fit` for figure inputs | Fit inputs and outputs. Use a local copy for numerical runs. |
| `TIC_FIG` | `paper/figures` | Figure output directory |

Set paths to absolute directories. Create output directories and populate the required inputs before running a historical stage. The optional ADS query helper reads `ADS_TOKEN` from the environment.

## Other surveys and catalogue checks

[Data, queries and methods](data/external/README.md) cover Gaia DR4, SDSS-V spectra, NEOWISE, AllWISE, SkyMapper, the PLATO footprint and Guest Observer table, January and March 2027 windows at Siding Spring and Cerro Tololo and the public catalogue cross-checks. The archived TESS ephemeris is unchanged. The Gaia and SDSS velocities are consistency checks. The independent infrared photometry cannot resolve a transit of the TESS depth.

Run `python scripts/external/check.py` with NumPy, Astropy and astropy-healpix to recompute [the comparison](data/external/results.json) offline. The ExoFOP and NASA catalogue counts are dated snapshots. Third-party archive extracts retain their original terms.

## AI Use Disclosure

The data analysis, code, and initial manuscript drafting were carried out with Claude (Anthropic), with manuscript completion and interim review assistance from Gemini (Google). Codex/GPT (OpenAI) assisted with review, code corrections, numerical checks, archival comparisons and manuscript revisions. Claude also carried out a pre-submission review with numerical checks and the resulting corrections. All of this work was done under the author’s direction.

## License

The [MIT License](LICENSE) covers the analysis code. [CC BY 4.0](LICENSE-CC-BY-4.0.txt) covers the author’s derived tables and figures. External catalogue extracts and survey products retain their original terms. The Claret (2017) coefficients retain their [VizieR catalogue terms](https://cds.unistra.fr/vizier-org/licences_vizier.html).
