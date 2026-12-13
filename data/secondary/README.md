# Additional TESS signals in v2.1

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

[The measurements](apertures.csv) compare all reductions in the 11 sectors where QLP lacks the dip. [This script](../../scripts/secondary/ffi_cutouts.py) reads 17 × 17 pixel stamps from the public MAST image cubes by byte range, for the [SPOC](https://doi.org/10.17909/0cp4-2j79) and [TICA](https://doi.org/10.17909/t9-9j8c-7d30) calibrations. QLP uses TICA images in these sectors. TESSCut no longer serves TICA cutouts. [A second script](../../scripts/secondary/apertures.py) builds the light curves.

- `difference`: subtract the median image of the sector after letting each frame shift and blur it with a 3 × 3 pixel kernel plus a sky plane. Fit the target PRF at the same time so that the kernel does not absorb its variations. Sum the residual image in circles of 1.0, 1.75, 2.5 and 3.0 pixels around the Gaia position. The last three are the small, standard and large QLP apertures of these sectors. Scale by the target flux from a PRF fit to the median image.
- `simple`: sum each aperture after subtracting the median of a 4–7 pixel annulus, and correct for crowding with the PRF scene.
- `neighbour`: flux of TIC 375035137 (T = 12.3, 2.2 pixels away) from a joint PRF fit, in units of its own flux.
- `qlp` and `qlp-raw`: the three QLP apertures after its spline filter, and the standard aperture before it.
- `spoc2min` and `tess-spoc`: the pipeline light curves. A radius of 0 means no circular aperture.

Two filters are applied with the same masks and box. `bw05` is the filter of the shared-sector table. `pw_bw03` is the rotation pre-whitening and 0.3 d biweight of the main analysis. The columns `main` hold the 3.962-day control dip. The [controls](aperture_controls.csv) repeat every fit at 160 phase shifts from 0.12 to 0.88 and combine the 11 sectors. Their scatter exceeds the white errors, so use it to judge significance.

Depths in ppm with white errors, and the control scatter in brackets:

| Sectors 27–39 | 1.261 d, `bw05` | 1.261 d, `pw_bw03` | 3.962 d, `pw_bw03` |
|---|---:|---:|---:|
| SPOC two-minute | 467 ± 110 [289] | 423 ± 100 [180] | 1052 ± 148 [272] |
| TESS-SPOC images | 528 ± 145 [266] | 463 ± 102 [157] | 927 ± 151 [247] |
| QLP, 1.75 px | 127 ± 104 [133] | 171 ± 98 [134] | 739 ± 145 [172] |
| QLP, 2.5 px | −243 ± 156 [196] | −194 ± 149 [191] | 928 ± 222 [304] |
| QLP, 3.0 px | −303 ± 195 [230] | −352 ± 187 [256] | 886 ± 278 [465] |
| QLP, 2.5 px, before its spline filter | −162 ± 182 [171] | −121 ± 150 [237] | 1251 ± 224 [319] |
| Our difference images, TICA, 1.0 px | 396 ± 158 [284] | 359 ± 119 [262] | 906 ± 175 [285] |
| Our difference images, TICA, 1.75 px | 354 ± 161 [259] | 324 ± 124 [185] | 1157 ± 183 [263] |
| Our difference images, TICA, 2.5 px | 213 ± 173 [242] | 272 ± 139 [181] | 1174 ± 205 [271] |
| Our difference images, TICA, 3.0 px | 130 ± 184 [257] | 68 ± 152 [289] | 1094 ± 225 [330] |
| TIC 375035137 alone, TICA | −21 ± 75 [108] | −6 ± 74 [129] | 174 ± 109 [151] |

- The disagreement is real. With `pw_bw03`, SPOC minus the standard QLP aperture is 617 ppm. The same difference at the control phases has a mean of −34 and a scatter of 154 ppm (4.2σ, none of 160 as far). With `bw05` the gap of 709 ppm is 2.4σ.
- Our 2.5 px aperture on the same TICA images lies 466 ppm above QLP with `pw_bw03` (2.5σ, 3 of 160 controls as far) and 455 ppm with `bw05` (1.8σ, 13 of 160). It agrees with SPOC within 1.3σ for both filters.
- Swapping the SPOC and TICA calibrations changes our depths by at most 49 ppm. The QLP flux lacks the dip before its spline filter. The bright neighbour shows no dip or brightening at this clock.
- Depths fall with aperture radius in QLP, where the 1.75 px aperture lies 365 ppm above the 2.5 px aperture (3.3σ). Our depths also fall towards 3.0 px. We cannot explain this trend.

These results favour a cause within the QLP image extraction. They do not identify the responsible step, so the conflict remains unresolved. No reduction detects the dip in this season alone above 3.3σ.

We also tried to regress the simple apertures on the SPOC image motion and sky level. That raised the control scatter and was dropped. The apertures, filters and season were chosen after the disagreement was known.

To repeat the measurement, store the [PRF calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) for camera 4 under `local/pix/prf/start_s0004`. The stamps need about 70 MB and the controls about 35 minutes.

```bash
python scripts/secondary/ffi_cutouts.py local/stamps
python scripts/secondary/apertures.py local/stamps local/pix/prf/start_s0004 local/qlp local/replay --controls
```

### Timing of the weaker dip

[The resampled clock](clock.csv) lists period offsets in microseconds and midpoint shifts in minutes near BTJD 2900, both relative to the BLS timing. [The script](../../scripts/secondary/clock.py) detrends each two-minute light curve once, fits a trapezoid on a grid and draws the 41 sectors with replacement 2,000 times (fixed seed). The mask is centred on the BLS timing with a margin of 40 minutes, so the spread is indicative. A 15-minute margin changes the 68% range by at most two minutes.

## Source tests

The [centroid script](../../scripts/pix/centroid.py) uses the method in the [pixel notes](../pix/SUMMARY.md) with the relevant signal timing. For the shorter period we discard ±0.075 d around the primary. For TIC 199547573 we use 2.643446 d, BTJD 2813.55397 and 1.486 h. Each fit uses a depth from the central 80% of the event relative to points one to three durations from its centre, measured in the same SPOC data. See the [short-period hypotheses](prf375.csv) and [TIC 199547573 hypotheses](prf199.csv). The relative chi-squared values compare source positions with the same sector coverage. They do not measure posterior odds. The [results](results.json) also give the χ² of a zero shift, which fits both signals as well as the target does, and the upper-tail probability of each feasible position on its own. The feasibility flag tests the median required eclipse fraction against unity.

[Short-period shifts](shifts375.npz) and [TIC 199547573 shifts](shifts199.npz) allow the offline calculation to recompute the local depths, χ² and two sensitivity tests. Each archive contains sector IDs, fractional local depths and white errors, CROWDSAP, observed sky shifts in mas and their scaled 2 × 2 covariance matrices in mas². The source IDs index the modelled fractions of total aperture light and predicted shifts for positions within 60 arcsec with full coverage. The comparison uses the three named neighbours for the short period and the seven feasible neighbours for TIC 199547573.

- For each possible host, fit one intrinsic eclipse fraction between zero and one to the sector depths with inverse-variance weights. Its predicted PDCSAP depth is that fraction times the host's aperture light fraction divided by CROWDSAP. For each sector rescale the centroid prediction by the ratio of new to old values of D/(1 − D), where D is the diluted aperture depth. Keep the centroid covariances fixed. The resulting χ² differences use centroid residuals alone.
- For the short period, also impose the shallower mean QLP depth from the 39 shared sectors on the SPOC model as a sensitivity check. We do not assume that the two reductions measure a common depth. Their different local baselines and apertures matter. For TIC 199547573, impose 75% of the measured depth instead. The CSV columns `p_abs` and `sigma_abs` are nominal under the adopted error model. The `sigma_dchi2` column is the square root of the positive part of Δχ² and has no calibrated significance interpretation.

Rebuild using the original SPOC files and a separate Python 3.12 environment with tess-prf 0.1.3, Astropy 6.1.7, NumPy 1.26.4, pandas 3.0.6, SciPy 1.17.1 and wotan 2.1.1. Set `TIC_PIX_OUT` to a working directory containing the [TESS PRF calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) under `prf/start_s0001` and `prf/start_s0004`. Run `python scripts/pix/centroid.py --signal short` and `python scripts/pix/centroid.py --signal 199`. The archived [southern](../pix/gaia_dr3_180as.csv) and [northern](field/gaia199.csv) scenes use Gaia DR3 sources within 180 arcsec.

## TIC 199547573 at 2.643 days

The [field model](../../scripts/secondary/field.py) uses TRICERATOPS 1.1.0, with cached inputs substituted for its catalogue and cutout downloads. It uses a different aperture approximation from the centroid analysis. No centroid likelihood enters the model.

- [Stellar catalogue](field/scene.json) from MAST on 13 December 2026. A TIC cone query centred on 240.721076256601°, 65.7837559493944° with radius 202.5 arcsec returned 52 rows. The [TIC disposition rule](https://arxiv.org/abs/2108.04778) removes duplicate TIC 1201274036 and keeps TIC 199547576 and TIC 1201274035. The same row mask applies to projected coordinates. The [field-star sample](field/199547573_gaia_background.csv) is the fixed Gaia background supplied by TRICERATOPS.
- [Folded photometry and apertures](field/photometry.npz) from [24 SPOC files](field/fits.sha256). We propagate J2000 positions using linear proper motions (zero when missing), project through each aperture WCS, and use the pipeline optimal pixels. We assume a depth of 700 ppm for dilution. The 72 ten-minute bins share the median standard error of 216 ppm. The model treats them as independent.
- [Robo-AO contrast curve](field/robo.csv) from [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=199547573), files 40396 and 46400, [Lamman et al. 2020](https://doi.org/10.3847/1538-3881/ab6ef1). The columns give separation in arcseconds and contrast in magnitudes. We apply the i′ curve in the TESS band without colour conversion. This approximation affects unresolved blends.

The seed tables [1](field/motion_1.csv), [2](field/motion_2.csv) and [3](field/motion_3.csv) each use one million draws per scenario. FPP is one minus the summed TP, PTP and DTP probabilities. NFPP sums the probabilities on all other TIC IDs. We average (FPP − NFPP)/(1 − NFPP) separately over runs to illustrate the effect of excluding all neighbours. This hypothetical exclusion requires additional evidence. The two reported neighbours' share is their mean combined probability divided by mean NFPP. The unconditioned 13.23% NFPP crosses the [Giacalone et al. threshold](https://arxiv.org/pdf/2002.00691#page=18) of 10% for a likely nearby false positive. In their two-minute sample, 85% of the signals above that threshold were nearby false positives. This model classification motivates resolved follow-up. It does not identify a particular star.

Replay the model offline in a separate Python 3.12 environment. The optional rebuild reads `TIC_RAW` and verifies the 24 FITS hashes. Use the main Python 3.13 environment for that step.

```bash
python scripts/secondary/field.py local/replay --rebuild
python3.12 -m venv local/tri
local/tri/bin/python -m pip install -r scripts/secondary/requirements-triceratops.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
local/tri/bin/python scripts/secondary/field.py local/replay --seeds 1 2 3
```

The last command always uses the archived photometry unless `--rebuild` is also supplied. The external catalogues, images and survey products retain their original terms.
