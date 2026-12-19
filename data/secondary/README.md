# Additional TESS signals

The [offline calculation](../../scripts/secondary/check.py) reads the archived sector depths, comparison windows, centroid fits and model probabilities. Run from the repository root with the [main dependencies](../../requirements.txt).

```bash
mkdir -p local
python scripts/secondary/check.py > local/secondary.json
cmp local/secondary.json data/secondary/results.json
```

## TIC 375035131 at 1.261 days

[Sector estimates](sectors.csv) are in ppm. The [original second BLS peak](../search/tic375035131_peaks.json) fixes the clock and a box of width 0.8 times the 1.49472 h search duration. Columns ending in `_white` give formal errors used for inverse-variance weighting. The [later-sector unmasked test](../oos/SUMMARY.md) uses a separate procedure.

- **Masked series.** Remove rotation and use a 0.3 d biweight on 41 SPOC two-minute light curves. Mask the main events using the fitted FFI timing, and protect the 1.261 d signal within 0.75 times its duration plus 15 minutes on either side. Discard main-event windows before measuring. For each [comparison phase](control_depths.csv), protect the trial box in the same way and refit the trend. The full-series and later-sector scores use the mean and population standard deviation of these 160 depths. Trial centres are 8.68 minutes apart for 71.75-minute boxes. The scores describe this particular grid and cannot be extrapolated to Gaussian tails.
- **Shared sectors.** Apply the same final 0.5 d biweight without pre-whitening to SPOC two-minute, TESS-SPOC full-frame-image (`ffi`, Sectors 1–69) and QLP light curves. Mask both signals within 0.75 times their respective duration plus 12 minutes, and exclude main windows. Here the primary clock uses 3.9620626 d, BTJD 2560.94480 and a 2.27 h duration. Blank columns denote the two sectors lacking a QLP counterpart and the sectors without TESS-SPOC image light curves. The [summary](results.json) gives the range of differences between separately weighted means after omitting one shared sector at a time. It also reports the simple mean of the per-sector differences, with equal weights for all shared sectors. The paired jackknife standard error is the population standard deviation of the N leave-one-out gaps multiplied by √(N − 1). Pairing keeps both reductions of each sector together. Independence between sectors remains an assumption. The products share observations and differ in upstream extraction and sampling.

The 41 masked sector depths give χ² = 108.2 for 40 degrees of freedom about their weighted mean using white errors alone. Treat the formal errors as weights and the phase scatter as a separate diagnostic. The matched-sector comparison shows its largest discrepancy in Sectors 27–39, where only 3 of 11 QLP sectors are positive. The negative QLP depth there means a mean brightening in the test window. TESS-SPOC light curves from the same 10-minute images show the dip in that season. Over the 31 early shared sectors, SPOC minus QLP is 422 ppm with inverse-variance weights and 396 ppm with equal weights. Omitting one sector at a time leaves 371–465 ppm, and the paired jackknife error is 125 ppm. The eight later shared sectors give −35 ± 265 ppm. The next section tests the discrepancy.

To regenerate [the sector estimates](../../scripts/secondary/photometry.py), set `TIC_RAW` as in the repository README and cache the 39 QLP FITS files as `local/qlp/qlp_sNNNN.fits`. The [QLP helper](../../scripts/qlp/qlp375.py) downloads the [39 specified products](qlp.sha256) from the public TESS archive and checks their SHA-256 digests, including cached files. The [SPOC manifest](spoc.sha256) records the two-minute products for this target. The `ffi` column also needs the binned TESS-SPOC light curve `$TIC_RAW/lc_ffi/375035131.npz`, which is external to the release. Append `--controls` to the last command to refit all 160 control phases. This can take hours. Allow floating-point roundoff when comparing depths.

```bash
mkdir -p local/qlp
manifest="$PWD/data/secondary/spoc.sha256"
(cd "$TIC_RAW/spoc2min" && sha256sum -c "$manifest")
python scripts/qlp/qlp375.py local/qlp --download-only
python scripts/secondary/photometry.py local/qlp local/replay
```

For the separate Table 2 test at 3.962 days, use the same verified QLP cache and the fitted FFI ephemeris. The following command uses one worker and re-fits the trend at 266 trial phases. Compare its output with the [Table 2 log](../qlp/qlp375_null_ffieph.log). The preliminary diagnostic printed by the download helper when run without `--download-only` uses a different ephemeris and a fixed trend.

```bash
python scripts/qlp/qlp375_null.py local/qlp 1 3.962035 2160.77567 _ffieph
```

### Sectors 27–39 with our own apertures

[The measurements](apertures.csv) compare all reductions in the 11 sectors of the season where QLP lacks the dip. [This script](../../scripts/secondary/ffi_cutouts.py) reads 17 × 17 pixel stamps from the public MAST image cubes by byte range, for the [SPOC](https://doi.org/10.17909/0cp4-2j79) and [TICA](https://doi.org/10.17909/t9-9j8c-7d30) calibrations. QLP uses TICA images in these sectors. TESSCut no longer serves TICA cutouts. [A second script](../../scripts/secondary/apertures.py) builds the light curves.

- `difference`: subtract the median image of the sector after letting each frame shift and blur it with a 3 × 3 pixel kernel plus a sky plane. Fit the target PRF at the same time so that the kernel does not absorb its variations. Sum the residual image in circles of 1.0, 1.75, 2.5 and 3.0 pixels around the Gaia position. The last three are the small, standard and large QLP apertures of these sectors. Scale by the target flux from a PRF fit to the median image.
- `simple`: sum each aperture after subtracting the median of a 4–7 pixel annulus, and correct for crowding with the PRF scene.
- `joint` and `neighbour`: fluxes of the target and of TIC 375035137 (T = 12.3, 2.2 pixels away) from one PRF fit to both stars, each in units of its own flux.
- `qlp` and `qlp-raw`: the three QLP apertures after its spline filter, and the standard aperture before it.
- `spoc2min` and `tess-spoc`: the pipeline light curves. A radius of 0 means no circular aperture.

Two filters are applied with the same masks and box. `bw05` is the filter of the shared-sector table. `pw_bw03` is the rotation pre-whitening and 0.3 d biweight of the main analysis. The columns `main` hold the 3.962-day control dip. The [controls](aperture_controls.csv) repeat every fit at 160 phase shifts from 0.12 to 0.88 and combine the 11 sectors. The second pair of files holds the [depths](apertures_common.csv) and [controls](aperture_controls_common.csv) in matched time bins. Their scatter exceeds the white errors, so use it to judge significance.

QLP, TESS-SPOC and our photometry reject different cadences. The files ending in `_common` therefore repeat the test in matched ten-minute bins. We require each other image series to have a point within three minutes of the QLP time and average at least three two-minute samples within five minutes of that time. The table gives depths in ppm with white errors, and the control scatter in brackets, for the `pw_bw03` filter:

| Sectors 27–39 | 1.261 d, own cadences | 1.261 d, matched bins | 3.962 d, matched bins |
|---|---:|---:|---:|
| SPOC two-minute (3–7 pixels) | 423 ± 100 [180] | 601 ± 104 [159] | 1027 ± 156 [252] |
| TESS-SPOC images | 463 ± 102 [157] | 522 ± 106 [170] | 859 ± 158 [261] |
| Ours, 1.0 px radius | 359 ± 119 [262] | 310 ± 124 [295] | 909 ± 185 [270] |
| Ours, 1.75 px | 324 ± 124 [185] | 281 ± 129 [214] | 984 ± 193 [296] |
| QLP, 1.75 px | 171 ± 98 [134] | 172 ± 98 [142] | 731 ± 147 [175] |
| Ours, 2.5 px | 272 ± 139 [181] | 104 ± 144 [247] | 1122 ± 215 [328] |
| QLP, 2.5 px | −194 ± 149 [191] | −92 ± 150 [195] | 747 ± 224 [310] |
| QLP, 2.5 px, before its spline filter | −121 ± 150 [237] | −93 ± 152 [197] | 1200 ± 227 [320] |
| Ours, 3.0 px | 68 ± 152 [289] | −39 ± 158 [412] | 1146 ± 235 [354] |
| QLP, 3.0 px | −352 ± 187 [256] | −317 ± 188 [274] | 816 ± 281 [429] |
| Target alone, joint fit | 267 ± 126 [246] | 184 ± 131 [306] | 1022 ± 196 [293] |
| TIC 375035137 alone | −6 ± 74 [129] | −125 ± 77 [179] | 52 ± 115 [149] |

Our rows use the TICA images. For the 1.261-day dip, changing the image calibration to SPOC changes the difference-aperture depths by at most 59 ppm in matched time bins. The [summary](results.json) compares each difference between two reductions with the same difference at the control phases.

- **SPOC and QLP disagree.** The gap in matched bins is 692 ppm with pre-whitening (control mean −23 ppm, scatter 168 ppm). None of the 160 controls is as far from its mean. With the 0.5-day biweight alone the gap is 697 ppm (mean 48 ppm, scatter 393 ppm). The centred scores are 4.26 and 1.65. Below, “times the control scatter” also means standard deviations above the mean control difference. This season was selected after inspecting the depths.
- **QLP and our photometry agree at equal radius.** Ours minus QLP is 109, 195 and 278 ppm at 1.75, 2.5 and 3.0 px, or 0.8, 1.0 and 0.6 times the control scatter. On each reduction's own cadences the 2.5 px gap was 466 ppm (2.5 times), so the choice of cadences explains part of the original disagreement.
- **Smaller apertures tend to give larger depths, but the evidence is mixed.** In QLP the 1.75 px depth exceeds the 2.5 px depth by 264 ppm, 2.3 times the control scatter (4 of 160 controls as far). In our light curves the 1.0 px depth exceeds the 2.5 px depth by 207 ppm, only 0.9 times the scatter (57 of 160). With the `bw05` filter that step is 2.1 times the scatter (6 of 160). SPOC exceeds our 2.5 px depth by 497 ppm (2.3 times, 2 of 160) and our 1.0 px depth by 290 ppm (1.3 times).
- **The added light is mainly that of TIC 375035137.** It is slightly brighter in the test windows, at 0.8 times its control scatter. The joint fit, which separates the two stars, is too noisy to settle the 1.261-day depth on the target. At 3.962 days it places the dip on the target (3.6 times the control scatter) and not on TIC 375035137 (0.3 times).

The 10-minute cadence and the image calibration do not explain the disagreement. The aperture, noise from the neighbour and the QLP processing could each contribute. These data do not identify the cause.

[The three QLP apertures in all 39 sectors](qlp_apertures.csv) show that this is specific to one season. In the other 28 sectors the small, standard and large apertures give 397 ± 61, 434 ± 86 and 527 ± 115 ppm (`pw_bw03`, white errors). Sectors 95–98 use 1×1, 3×3 and 5×5 squares. The 24 remaining sectors with circular apertures give 376 ± 67, 403 ± 101 and 494 ± 126 ppm. Across all 28, small minus large is −130 ± 112 ppm there, against 523 ± 123 ppm in Sectors 27–39 (paired sector jackknife). The dip is therefore not confined to small apertures in general. The `bw05` filter gives the same order of depths with larger scatter.

We also tried to regress the simple apertures on the SPOC image motion and sky level. That raised the control scatter and was dropped. The apertures, filters and season were chosen after the disagreement was known.

To repeat the measurement, store the [PRF calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) for camera 4 under `local/pix/prf/start_s0004`. The stamps need about 70 MB and the controls about 45 minutes.

```bash
python scripts/secondary/ffi_cutouts.py local/stamps
python scripts/secondary/apertures.py local/stamps local/pix/prf/start_s0004 local/qlp local/replay --controls
```

### Timing of the weaker dip

[The resampled clock](clock.csv) lists period offsets in microseconds and midpoint shifts in minutes near BTJD 2900, both relative to the BLS timing. [The script](../../scripts/secondary/clock.py) detrends each two-minute light curve once, fits a trapezoid on a grid and draws the 41 sectors with replacement 2,000 times (fixed seed). The primary mask uses the fitted FFI timing. The weaker dip’s mask uses its BLS timing with a margin of 40 minutes, so the spread is indicative. A 15-minute margin changes the 68% range by at most two minutes.

## Source tests

The [centroid script](../../scripts/pix/centroid.py) uses the method in the [pixel notes](../pix/SUMMARY.md) with the relevant signal timing. For the shorter period we discard ±0.075 d around the primary. For TIC 199547573 we use 2.643446 d, BTJD 2813.55397 and 1.486 h. Each fit uses a depth from the central 80% of the event relative to points one to three durations from its centre, measured in the same SPOC data. See the [short-period hypotheses](prf375.csv) and [TIC 199547573 hypotheses](prf199.csv). The relative chi-squared values compare source positions with the same sector coverage. They do not measure posterior odds. The [results](results.json) also give the χ² of a zero shift, which fits both signals as well as the target does, and the upper-tail probability of each feasible position on its own. The feasibility flag tests the median required eclipse fraction against unity.

[Short-period shifts](shifts375.npz) and [TIC 199547573 shifts](shifts199.npz) allow the offline calculation to recompute the local depths, χ² and sensitivity tests. Each archive contains sector IDs, fractional local depths and white errors, CROWDSAP, observed sky shifts in mas and their scaled 2 × 2 covariance matrices in mas². The source IDs index the modelled fractions of total aperture light and predicted shifts for positions within 60 arcsec with full coverage. The comparison uses the three named neighbours for the short period and the seven feasible neighbours for TIC 199547573.

- For each possible host, fit one intrinsic eclipse fraction between zero and one to the sector depths with inverse-variance weights. Its predicted PDCSAP depth is that fraction times the host's aperture light fraction divided by CROWDSAP. For each sector rescale the centroid prediction by the ratio of new to old values of D/(1 − D), where D is the diluted aperture depth. Keep the centroid covariances fixed. The resulting χ² differences use centroid residuals alone.
- For the short period, also impose the shallower mean QLP depth from the 39 shared sectors on the SPOC model as a sensitivity check. We do not assume that the two reductions measure a common depth. Their different local baselines and apertures matter. For TIC 199547573, reduce either the common corrected depth or each fitted intrinsic fraction to 75% of its original value. The comparison uses the same seven feasible neighbours throughout. Even at 75% depth the eighth would require more than four times its own flux at median throughput. The CSV columns `p_abs` and `sigma_abs` are nominal under the adopted error model. The `sigma_dchi2` column is the square root of the positive part of Δχ² and has no calibrated significance interpretation.

Rebuild using the original SPOC files and a separate Python 3.12 environment with tess-prf 0.1.3, Astropy 6.1.7, NumPy 1.26.4, pandas 3.0.6, SciPy 1.17.1 and wotan 2.1.1. Set `TIC_PIX_OUT` to a working directory containing the [TESS PRF calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) under `prf/start_s0001` and `prf/start_s0004`. Run `python scripts/pix/centroid.py --signal short` and `python scripts/pix/centroid.py --signal 199`. The archived [southern](../pix/gaia_dr3_180as.csv) and [northern](field/gaia199.csv) scenes use Gaia DR3 sources within 180 arcsec.

## TIC 199547573 at 2.643 days

Two [APOGEE velocities](../external/README.md#tic-199547573) disfavour an eclipsing binary star with a circular orbit on the target. One velocity is flagged as suspect, and at twice the period a small eccentricity removes the limit. The model below does not use them. Nearly all of its false-positive probability lies on neighbouring stars, which they do not test.

The [field model](../../scripts/secondary/field.py) uses TRICERATOPS 1.1.0, with cached inputs substituted for its catalogue and cutout downloads. It uses a different aperture approximation from the centroid analysis. No centroid likelihood enters the model.

- [Stellar catalogue](field/scene.json) from MAST on 13 December 2026. A TIC cone query centred on 240.721076256601°, 65.7837559493944° with radius 202.5 arcsec returned 52 rows. The [TIC disposition rule](https://arxiv.org/abs/2108.04778) removes duplicate TIC 1201274036 and keeps TIC 199547576 and TIC 1201274035. The same row mask applies to projected coordinates. The [field-star sample](field/199547573_gaia_background.csv) is the fixed Gaia background supplied by TRICERATOPS.
- [Folded photometry and apertures](field/photometry.npz) from [24 SPOC files](field/fits.sha256). We propagate J2000 positions using linear proper motions (zero when missing), project through each aperture WCS, and use the pipeline optimal pixels. We assume a depth of 700 ppm for dilution. The 72 ten-minute bins share the median standard error of 216 ppm. The model treats them as independent.
- [Robo-AO contrast curve](field/robo.csv) from [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=199547573), files 40396 and 46400, [Lamman et al. 2020](https://doi.org/10.3847/1538-3881/ab6ef1). The columns give separation in arcseconds and contrast in magnitudes. We apply the i′ curve in the TESS band without colour conversion. This approximation affects unresolved blends.

The seed tables [1](field/motion_1.csv), [2](field/motion_2.csv) and [3](field/motion_3.csv) each use one million draws per scenario. FPP is one minus the summed TP, PTP and DTP probabilities. NFPP sums the probabilities on all other TIC IDs. We average (FPP − NFPP)/(1 − NFPP) separately over runs to illustrate the effect of excluding all neighbours. This hypothetical exclusion requires additional evidence. The two reported neighbours' share is their mean combined probability divided by mean NFPP. The unconditioned 13.23% NFPP crosses the [Giacalone et al. threshold](https://arxiv.org/pdf/2002.00691#page=18) of 10% for a likely nearby false positive. In their two-minute sample, 85% of the signals above that threshold were nearby false positives. This model classification motivates resolved follow-up. It does not identify a particular star.

The [offline calculation](../../scripts/secondary/check.py) matches the seven neighbours by Gaia ID and weights their individual probabilities by exp(−Δχ²/2). Each seed is renormalized before averaging. The Gaussian centroid assumption and the use of the photometric depths in both calculations make this a sensitivity check. All probabilities in the table are fractions.

| Depth model for TIC 199547573 | Minimum Δχ² | Mean weighted NFPP | Mean weighted FPP |
|---|---:|---:|---:|
| Common corrected depth, 671 ppm | 25.156 | 1.05 × 10⁻⁷ | 0.001596 |
| Fitted intrinsic fraction per host | 20.059 | 3.42 × 10⁻⁷ | 0.001596 |
| Common corrected depth, 503 ppm | 13.401 | 4.44 × 10⁻⁵ | 0.001640 |
| 75% of each fitted intrinsic fraction | 7.948 | 1.20 × 10⁻⁴ | 0.001716 |

Replay the model offline in a separate Python 3.12 environment. The optional rebuild reads `TIC_RAW` and verifies the 24 FITS hashes. Use the main Python 3.13 environment for that step.

```bash
python scripts/secondary/field.py local/replay --rebuild
python3.12 -m venv local/tri
local/tri/bin/python -m pip install -r scripts/secondary/requirements-triceratops.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
local/tri/bin/python scripts/secondary/field.py local/replay --seeds 1 2 3
```

The last command always uses the archived photometry unless `--rebuild` is also supplied. The external catalogues, images and survey products retain their original terms.
