# Pixel analysis of TIC 375035131

The [pixel analysis scripts](../../scripts/pix/) cover centroids, difference imaging and TRICERATOPS. These notes record the original runs with Python 3.12, NumPy 1.26 and tess-prf 0.1.3. See the [manuscript](../../paper/main.pdf) for the final interpretation and the young-star tests.

Ephemeris used throughout (unless stated): P = 3.962060 d, T0 = 2291.52385 BTJD, T14 = 2.27 h.

## 0. Main results

| Quantity | Value |
|---|---|
| Sky-frame in-transit centroid shift, 41 SPOC 2-min sectors | ΔRA cosδ = −1.78 ± 0.85 mas, ΔDec = −0.80 ± 0.87 mas (corr −0.04) |
| Shift predicted if the target is the source | (−1.21, −0.95) mas → χ² = 76.9 for 82 dof (p = 0.64) |
| TIC 375035134 (18.6″) as source | predicted (+2.9, +4.4) mas; χ² = 166.5/82 (p = 1.1e−7, 5.3σ); Δχ² = +89.6 vs target |
| TIC 375035130 (19.5″) as source | predicted (+5.8, −3.8) mas; χ² = 165.4/82 (p = 1.4e−7, 5.3σ); Δχ² = +88.5 |
| TIC 375035137 (45.5″) as source | predicted (+4.2, +3.6) mas; χ² = 179.9/82 (p = 2.7e−9, 5.9σ); Δχ² = +103.0 |
| All other Gaia DR3 sources < 90″ (22) | Δχ² ≥ 84 (absolute ≥ 5.0σ); 20 of 22 also cannot produce the depth even if 100 % eclipsed |
| Sensitivity to profile, depth and model uncertainty | Minimum Δχ² of 44.8 across eight initial tests (the nominal model and seven variants), 28.5 and 27.6 in two combined tests |
| Source location from centroids (free point source) | best (+1.0″, 0.0″); 99.73 % region within 6.3″ of the target |
| Stacked FFI difference image (32 sectors, S1–S69) | peak SNR 7.3 at (+2″, −2″) (4″ bins); SNR-weighted centroid (+3.3 ± 2.1″, +0.2 ± 1.8″) |
| Joint PRF fit of per-sector difference images | source at (+0.75 ± 1.69″, +0.50 ± 1.70″), 0.9″ from target; Δχ²(target) = 0.33 |
| Difference-image exclusion of neighbours (2 dof) | 375035134: Δχ² = 59.5 (7.4σ); 375035130: 63.0 (7.6σ); 375035137: 85.2 (9.0σ) |
| TRICERATOPS FPP / NFPP (white errors, 10 seeds, N = 10⁶) | FPP = 0.25 ± 0.03, NFPP = 0.22 ± 0.02; **setup-dependent**: 0.08–0.27 / 0.07–0.24 over all 16 runs |
| TRICERATOPS FPP / NFPP (red-noise-scaled errors, primary light curve, 5 seeds; Table 5 of the paper) | FPP = 0.48 ± 0.01, NFPP = 0.45 ± 0.01, conditional FPP = 0.044 ± 0.005 |
| TRICERATOPS FPP (white-error runs) conditional on excluding all nearby-star scenarios | 0.036 ± 0.010 (adopted); 0.019–0.052 over all runs; dominated by STP (planet around an unresolved bound companion) |

**Correction of an earlier claim.** The earlier CTOI note stated that the 18″ neighbour would produce a ~16 mas shift
excluded at 20σ and the 45″ neighbour 48σ. That used Δc = −depth × (true neighbour offset), which is wrong for SPOC's very
small apertures (3–7 pixels here): only the PRF wing of a neighbour enters the aperture, so its flux-weighted centroid
*inside the aperture* is only 0.28–0.42 px (median) from the aperture-scene centroid. Correct predicted shifts are 3–7×
smaller (5.3–6.9 mas), and the exclusion significance is ~5–6σ (absolute) / Δχ² ≈ 90–100, not 20–48σ. The measured mean shift
(−1.8 ± 0.85, −0.8 ± 0.87 mas) is consistent with the earlier −1.5 ± 0.8 mas (component not stated there).

## 1. Sky-frame centroid test (2-min SPOC, 41 sectors: 1–13, 27, 29–37, 39, 62–69, 87, 89, 90, 93–98)

Script: `centroid.py` (log `centroid_log.txt`; per-sector table `centroid_sectors.csv`; hypotheses `centroid_hypotheses.csv`;
arrays `centroid_results.npz`). Sensitivity: `centroid_sens.py` (`centroid_sensitivity.csv`, `centroid_sens_log.txt`).
Fine location map: `centroid_locmap.py` (`centroid_locmap_log.txt`).

**Measurement.** QUALITY = 0 cadences; PDCSAP flux and MOM_CENTR1/2 each detrended with a 0.5-d biweight (wotan) fitted to
out-of-transit points (|phase| > 0.75 T14) and interpolated; 5×MAD symmetric clipping of flux and centroid residuals.
Per sector: shift = mean(in-transit, |phase| < 0.4 T14 = ±0.91 h) − mean(local baseline, T14 < |phase| < 3 T14).
Per-sector error = 1.4826·MAD(baseline) × sqrt(1/n_in + 1/n_loc), multiplied (if > 1) by the ratio of the empirical
null scatter (same statistic at 169 shifted phases, real transit window excluded) to that formal error (factor 1.0–2.0,
median ≈ 1.0). Shifts converted from CCD column/row to (ΔRA cosδ, ΔDec) with the local Jacobian of the aperture-HDU WCS
(stamp coordinates = MOM_CENTR − CRVAL1P/CRVAL2P; verified: the observed out-of-transit MOM_CENTR agree with the WCS +
PRF scene prediction to 0.04 px rms). Full 2×2 covariance propagated. Inverse-covariance weighted mean;
χ² = 91.3/80 (χ²_red = 1.14), errors then scaled by sqrt(1.14) = 1.07.
- Result: **ΔRA cosδ = −1.78 ± 0.85 mas, ΔDec = −0.80 ± 0.87 mas** (corr −0.04).
- With formal (white) errors only: −1.80 ± 0.72, −0.61 ± 0.74 mas, χ²_red = 1.35.
- Empirical check: the weighted mean at 169 phase offsets has std 0.88 (RA) and 0.93 mas (Dec), i.e. the adopted errors
  may be ~4–7 % too small; inflating them accordingly lowers all Δχ² below by ≤ 13 %.
- Median single-sector 1σ: 5.6 mas (RA), 6.0 mas (Dec).
- Distance of the mean from zero: χ² = 5.4 (2 dof, p = 0.07); from the target prediction: 0.7σ.

**Depth used for predictions.** In-window PDCSAP depth with the same estimator (all 41 sectors):
**1145 ± 86 ppm** (white error). NB: the 41 per-sector in-window depths scatter with χ² = 138 for 40 dof about this mean,
so a realistic error is ≈ ±160 ppm (×1.86). This motivates the ±25 % depth sensitivity test below. The depth entering the centroid prediction is the dip in the
*aperture* (SAP) flux, D_SAP = D_PDC × CROWDSAP (per sector, 0.69–0.90).

**Predictions.** For each sector a background-free scene model of the 11×11 stamp: all Gaia DR3 sources (positions propagated
with proper motion to the sector mid-epoch; T magnitudes from Gaia G, BP−RP via Stassun et al. 2019 eq. 1, target
fixed to TIC Tmag 13.458) rendered with the official TESS PRF models (camera/CCD/position-interpolated, sectors 1–3 vs 4+
model sets; `TESS_PRF` package). With the centroid aperture (aperture bit 8; identical to the optimal aperture here,
3–7 pixels): c_ap = flux-weighted centroid of the full scene inside the aperture, c_j,ap = centroid of source j's PRF
inside the aperture; predicted shift Δc_j = −D_SAP (c_j,ap − c_ap)/(1 − D_SAP), then mapped to the sky with the same
Jacobian. The model crowding (target fraction of aperture flux) agrees with SPOC CROWDSAP to −0.016 ± 0.025.
Also computed: the eclipse depth source j would need, ε_j = D_SAP · F_ap / (f_j A_j).

**Hypothesis tests** (χ² of the 41 observed 2-D shifts vs per-sector predictions, 82 data, no free parameters):

| Source | sep, PA | Tmag | needed ε (median) | χ² | Δχ² vs target | absolute p → σ |
|---|---|---|---|---|---|---|
| target TIC 375035131 | 0″ | 13.46 | 0.12 % | 76.9 | 0 | 0.64 → 0.5σ |
| TIC 375035134 | 18.6″, 223° | 16.29 | 2.5 % | 166.5 | 89.6 | 1.1e−7 → 5.3σ |
| TIC 375035130 | 19.5″, 283° | 17.66 | 9.1 % | 165.4 | 88.5 | 1.4e−7 → 5.3σ |
| Gaia 5477414776622603904 | 38.1″, 7° | 18.24 | 49 % (>100 % in some sectors) | 256.3 | 179.4 | 9.1σ |
| TIC 375035137 | 45.5″, 234° | 12.29 | 0.54 % | 179.9 | 103.0 | 2.7e−9 → 5.9σ |
| Gaia 5477413917629105408 | 61.9″, 201° | 15.26 | 33 % (>100 % in some) | 219.7 | 142.8 | 7.7σ |
| 20 other Gaia sources < 90″ | 26–88″ | 16.3–20.2 | > 100 % (impossible) | 161–224 | 84–147 | ≥ 5.0σ |

("σ" = two-sided Gaussian equivalent of the χ² p-value with 82 dof.) Δχ² is the log-likelihood-ratio statistic between
two fully specified hypotheses; the absolute p-value is the conservative stand-alone rejection.

**Sensitivity** (`centroid_sensitivity.csv`): Δχ²(neighbour − target) for 375035134 / 375035130 / 375035137:
- PRF baseline 89.6 / 88.5 / 103.0; depth ×0.75: 59.9 / 52.8 / 67.6; ×1.25: 124 / 133 / 145;
- + 0.07 px per-sector model systematic in (c_j,ap − c_ap): 84.6 / 83.8 / 97.6; depth ×0.75 and that systematic: 57.9 / 51.2 / 65.5;
- Gaussian PSF (pixel-integrated) σ = 0.6 / 0.7 / 0.8 px: 107 / 94 / 226; 73 / 66 / 189; 47 / 45 / 152.
- The two fainter feasible stars, TIC 737169488 (38″) and TIC 375035144 (62″), give 179 / 143 for the baseline and minima of 93.7 / 87.0 across the eight initial tests.
- The broad Gaussian (σ = 0.8 px) fits the out-of-transit centroids less well than the PRF (0.069 versus 0.036 px rms). Combining this Gaussian with 75% depth gives Δχ² = 33.0 / 28.5 / 98.0. Adding the 0.07 px uncertainty gives 32.0 / 27.6 / 94.9. TIC 375035130 has the smallest absolute rejection in both tests (2.10σ and 1.89σ, compared with at least 3.02σ across the first eight). The target fits better in every test.

**One eclipse depth per source** (`constant_depth.py`, [result](constant_depth.json)). The test above gives every source the same PDCSAP depth in all sectors. A constant eclipse on a neighbour would change that depth with the neighbour's share of the aperture flux. With one eclipse depth per star, fitted to the 41 sector depths, χ² rises to 180.4, 183.0 and 212.0 for TIC 375035134, 375035130 and 375035137 (6.0, 6.1 and 7.4σ if the fitted depth is taken as exact). The depth error is common to all sectors. Including it, with the depth errors scaled by 1.86, leaves 3.4, 2.9 and 3.6σ, and 3.2, 2.7 and 3.3σ for the common PDCSAP depth. A joint fit of shifts and depths, with the depth errors scaled by 1.86, favours the target by Δχ² = 50.8, 39.5 and 53.6. The sector depths alone do not separate the sources (scaled χ² 36–40).

**Source location** (`centroid_locmap.py`): a point source at arbitrary sky offset (no brightness constraint), same data:
χ²_min = 76.4 at (+1.0″, 0.0″); Δχ² at the target = 0.50; 68.3 / 95.4 / 99.73 % regions lie within **3.5″ / 5.0″ / 6.3″** of
the target. The nearest known Gaia source is 18.6″ away. The test cannot exclude sources closer than ~5″ (e.g. unresolved
companions or background stars blended with the target).

**Known-answer checks.** (1) Observed out-of-transit MOM_CENTR vs the PRF scene model: 0.04 px rms per sector (mean offsets
−0.01, +0.03 px), validating the WCS / CCD-coordinate convention and the scene. (2) Rotational modulation (which is on the
target): regressing high-passed centroids on SAP flux gives an empirical (c_target − c_ap) per sector; the "target"
hypothesis built from these slopes gives χ² = 78.8/82 (PRF version 76.9). The slopes and the PRF-model values agree on
average (y: −0.081 vs −0.070 px; x: −0.023 vs −0.009 px) but differ by 0.06–0.08 px rms per sector, far more than the
formal slope errors (0.004 px) — either the slopes include pointing-jitter systematics (tiny aperture) or the PRF model has
per-sector errors of that size; the 0.07 px systematic variant above covers the latter. (3) Empirical null of the combined
shift (above). No synthetic-injection test was run: the estimator is linear and the transit window is masked in the
detrending, so an injected box shift is recovered exactly by construction.

## 2. Stacked sky-frame difference image (TESS-SPOC FFI TPFs, 32 sectors: 1–13, 27, 29–37, 39, 62–69)

Script: `diffimg.py <tpf_dir> [clip]` (logs `diffimg_log_clip6.txt` = adopted, `diffimg_log_noclip.txt`;
results `diffimg_results_clip6.npz`, `diffimg_summary_clip6.json`, per-sector `diffimg_sectors_clip6.csv`).
Diagnostic: `diffimg_diag.py` (`diffimg_diag_log.txt`). Figure: `fig_diffimg.py _clip6`. TPFs (354 MB) downloaded from
MAST S3 (`fetch_tpf.sh`) to temporary storage.

**Method.** QUALITY = 0 cadences (30-min S1–13, 10-min S27–39, 200-s S62–69). Each pixel time series detrended with a
0.5-d biweight fitted to out-of-transit cadences; per sector D_pix = mean(local baseline, T14 < |phase| < 3 T14) −
mean(in-transit, |phase| < 0.4 T14); per-pixel noise = std of the same statistic at 81 shifted phases. Normalised by the
target flux from a fit of the out-of-transit mean image with the PRF scene model (s·M + b; fit rms 0.6–1.3 % of the peak;
target flux 646–684 e⁻/s). Each 21″ pixel spread over 4″ sky bins (11×11 sub-sampling, using the sector WCS), inverse-
variance weighted mean per bin with correctly propagated errors (adjacent bins are strongly correlated).
**One sector-pixel was masked** by a uniform rule |D/σ_null| > 6: S29, a stamp-edge pixel ~97″ from the target (z = +24.8),
which alone produced a spurious SNR ≈ 5 feature at (−55″, −80″) in the unmasked stack (its per-sector z in all other 31 sectors
sums to −2.0σ). Nothing else exceeds the rule. All numbers below are for the masked stack; the unmasked values are given
where they differ.

**Results** (with Gaia DR3 proper motion propagated from J2016.0 to each sector mid-epoch: each sector's stacked map and the free sky offset in the joint PRF fit co-move with the target's proper motion, while each named neighbour is propagated with its own proper motion):
- Peak SNR **7.3** at (+2″, −2″) (bin centre, 4″ bins; 3″ from the target). Map value in the target bin 347 ppm of target
  flux (SNR 6.4; the central pixel holds ~34 % of the PRF, so this corresponds to a ~1000 ppm total dip).
- SNR-weighted centroid (bins with SNR > 0 within 42″ = 2 px of the peak): **(+3.3″, +0.2″) ± (2.1″, 1.8″)** (bootstrap over
  sectors, 500 resamples, fixed region), offset 3.3″ ≈ 1.7σ from the target. This is a crude statistic (positive noise
  in the region pulls it); prefer the PRF fit below.
- Bootstrap of the peak location: within 6″ of the target in 81 % of resamples, within 20″ in 94 % (unmasked: 54 % / 61 %,
  because of the S29 artefact). Highest SNR more than 30″ from the target: 4.3 (at (+30″, −26″)); most negative −3.5.
- **Joint PRF fit** (single point source, free sky position relative to the target's epoch position + amplitude, all 32 sectors × 121 pixels, per-pixel null noise,
  errors scaled by χ²_red = 1.126): position **(+0.75″, +0.50″), σ = (1.69″, 1.70″), corr 0.20** → 0.90″ from the target;
  Δχ²(target position) = 0.33; amplitude 1285 ± 134 ppm of the target flux (on-target interpretation = depth; cf. 1145 ±
  86 ppm in-window PDCSAP depth). Signal vs no-signal Δχ² = 103.6.
  Source fixed at a neighbour's epoch-propagated position (amplitude free; Δχ² relative to the best fit, 2 dof): TIC 375035134 Δχ² = 59.5
  (7.4σ), TIC 375035130 Δχ² = 63.0 (7.6σ), TIC 375035137 Δχ² = 85.2 (9.0σ). (The best-fit amplitudes at those positions,
  706 / 497 / 426 ppm of the target flux, are just what a misplaced PRF can absorb of the on-target signal; they are not
  the eclipse depths those stars would need.) Without proper-motion propagation (fixed J2016.0 coordinates) the best position was (+0.75″, +0.75″) and the three neighbour Δχ² were 59.5 / 63.1 / 85.3 (unmasked stack: 52.0 / 55.4 / 74.1).
- Caveat: PRF model errors are not propagated into the difference-image fit beyond the χ²_red scaling.

## 3. Figures

The [centroid shifts](../../paper/figures/fig_centroid.pdf) compare the 41 two-minute sectors with predictions for different hosts. The [stacked difference image](../../paper/figures/fig_diffimg.pdf) uses 32 FFI sectors. North is up and east is left.

## 4. TRICERATOPS

Scripts: `tric_oldlog.py` (earlier log), `tric_multi.py` (new runs; logs `tric/tric_multi_log_batch1.txt`,
`tric/tric_multi_log_batch2.txt`; per-run scenario tables `tric/probs_*.csv`, `tric/run_*.json`; star table `tric/stars.csv`).
Package: triceratops 1.1.0 (uses PyTransit). Setup as the earlier `tric.py`: folded 2-min PDCSAP light curve from all 41
sectors (0.5-d biweight, transit masked), ±0.3 d, 10-min phase bins (86 points), single error = median bin error 273 ppm;
apertures = SPOC 2-min optimal apertures of S13, 39, 69, 96; TessCut images for the scene; tdepth = 1084 ppm
with a search radius of 10 px; no contrast curve; `dilution_corrected=True`.

### (a) Earlier run (`$R/logs/tric.txt`; N unknown, only the 10 most probable scenarios printed)
FPP = 1 − (TP + PTP + DTP) = 1 − (0.4315 + 0.4246 + 0.0105) = **0.1334** (reproduces the log). NFPP (log) = 0.117, of which
the listed nearby-star scenarios give 0.1150: 375035134 NTP 0.0476; 375035137 NTP 0.0376, NEBx2P 0.0153, NEB 0.0072;
375035130 NEB 0.0073 (unlisted nearby ≈ 0.0020). Target-position false positives: STP 0.0152 + BTP 0.0010 + unlisted
≈ 0.0003 = 0.0164. **Conditional FPP** after removing *all* nearby-star scenarios (NTP, NEB, NEBx2P on every TIC star other
than the target, i.e. on TIC 375035134, 375035130, 375035137 and the fainter ones such as TIC 737169488 and 375035144 — all
≥ 18″ away and assumed excluded in this conditional calculation) and renormalising: 0.0164/(1 − 0.117) =
**0.019** (bounds 0.018–0.021 given the unlisted scenarios).

### (b) New runs, N = 10⁶ per scenario
Script `tric_multi.py` (one target initialisation, then several `calc_probs` calls; `np.random.seed(seed)` before each),
aggregation `tric_aggregate.py` → `tric/runs_summary.csv`, `tric/aggregate_log.txt`. calc_probs takes ~60–100 s per run
at N = 10⁶ on 3 cores (~0.8 GB RAM). Configurations:
- **new** (adopted): refined ephemeris (P = 3.962060 d, T0 = 2291.52385 BTJD, mask 2.27 h) and `exptime` = 10 min, i.e. the
  model is integrated over the 10-min phase-bin width (the package default of 2 min is too sharp for data averaged in
  10-min bins);
- **old**: exactly the earlier tric.py choices (P = 3.962064, T0 = 2291.5220, mask 2.2 h, exptime 2 min);
- **new2** / **old10**: new ephemeris with 2-min exptime / old ephemeris with 10-min exptime (to separate the two effects).

| config | runs (seeds) | FPP mean ± std [range] | NFPP mean ± std [range] | conditional FPP mean ± std [range] |
|---|---|---|---|---|
| new (adopted) | 10 (1–10) | 0.245 ± 0.026 [0.197–0.270] | 0.218 ± 0.021 [0.179–0.243] | 0.036 ± 0.010 [0.022–0.052] |
| new2 | 2 | 0.17, 0.22 | 0.15, 0.18 | 0.025, 0.049 |
| old10 | 2 | 0.13, 0.18 | 0.11, 0.14 | 0.023, 0.048 |
| old | 2 | 0.083, 0.101 | 0.065, 0.067 | 0.019, 0.036 |
| earlier run (N unknown) | 1 | 0.133 | 0.117 | 0.019 |

Scenario families, adopted config (10 seeds): planet on the target (TP + PTP + DTP) 0.73–0.80; STP 0.016–0.038; BTP ≈ 0.0015;
BEB + BEBx2P ≈ 0.0007; target EB scenarios (EB, PEB, SEB, DEB and x2P) < 0.0002; nearby-star scenarios: TIC 375035137
0.11–0.15 (NTP, NEB, NEBx2P), TIC 375035134 0.050–0.070 (almost all NTP), TIC 375035130 0.015–0.021 (NEB), all others
≤ 0.004 (mainly TIC 737169488 NEBx2P).
**Conditional FPP**: removed scenarios = every NTP, NEB and NEBx2P on every star other than the target (TIC 375035134,
375035130, 375035137, 737169488, 375035144 and the rest of the TRICERATOPS star list, all ≥ 18″ from the target;
the centroid model disfavours the modelled neighbours within 90″ and the difference-image fit places the
source near the target. Neither likelihood enters TRICERATOPS). Kept: TP, PTP, DTP (planet) and STP, BTP, EB, EBx2P, PEB, PEBx2P, SEB, SEBx2P, DEB,
DEBx2P, BEB, BEBx2P (false positives at the target position, which pixel data cannot test). Conditional FPP =
Σ(kept FP)/Σ(kept) = **0.036 ± 0.010 (range 0.022–0.052) for the adopted setup; 0.019–0.052 over all 16 runs**. It is
dominated by STP.

Honest reading: FPP changes by a factor ~2.5 between the old and new setups, although the changes (2.6-min shift of T0,
model integration time) are small; the main sensitivity is in the nearby-star (NTP/NEB) probabilities, i.e. exactly the
scenarios the pixel tests disfavour. The seed-to-seed scatter at N = 10⁶ is ±0.03 in FPP and ±0.01 in the conditional FPP. I
could not reproduce the earlier FPP = 0.13 / NFPP = 0.12 with its exact setup (0.08–0.10 / 0.07 at N = 10⁶); the earlier
N is not recorded and the package version may differ. The conditional FPP is the more stable number (0.02–0.05 in all
setups).

### Caveats
- TRICERATOPS took the TIC v8 parameters (M = 0.43 M☉, R = 0.43 R☉, Teff = 3226 K), which come from main-sequence relations.
  The star is 1.18 mag above the empirical dwarf sequence (population scatter 0.41 mag). Its true radius is probably larger and the priors on
  bound companions (PTP, PEB, STP, SEB) and on the planet radius are field-star priors not appropriate for a young star.
- No high-resolution imaging/contrast curve: unresolved bound companions and background stars within ~1–2″ (STP, SEB, PTP,
  PEB, BTP, BEB) are limited only by priors and the light-curve shape. The conditional FPP is dominated by STP (planet around
  an unresolved companion), which TRICERATOPS counts as a false positive even though it is still a transiting planet.
- A single white-noise error (273 ppm per 10-min bin) is used; red noise is ignored.
- MC scatter at N = 10⁶ is large (see table) because the marginal likelihoods are dominated by few high-likelihood draws;
  quote ranges, not single values. FPP < 0.015 / NFPP < 10⁻³ ("validated") is not reached in any run.

The white-error NFPP of 0.218 exceeds the [Giacalone et al.](https://arxiv.org/pdf/2002.00691#page=20) threshold of 0.1 for a likely nearby false positive. The young-star sensitivity runs in the paper give lower NFPPs of 0.073 and 0.061, still above the validation threshold of 0.001. No model includes a joint localization likelihood.

Giacalone et al. (Section 4.1) also find the FPP alone unreliable for signals with SNR below 15. They define the SNR as the observed depth over the combined differential photometric precision (CDPP), times the square root of the number of transits. The [2-hour CDPP values](cdpp.csv) in the headers of the 41 SPOC light curves have a transit-weighted rms of 1,995 ppm. The box depth of 1,091 ppm over 225 transits then gives SNR 8.2, close to the depth over the empirical scatter (8.7). The default `estimate_cdpp` method of lightkurve 2.4.2 (68 cadences, last column) uses a 101-cadence filter. At two-minute cadence that window is 3.4 hours long and removes most of the noise on transit timescales. It returns 515 ppm for PDCSAP flux, which would give SNR 32. These are estimates with different noise conventions. Giacalone et al. use lightkurve values and the depth before the correction for crowding, so their limit of 15 does not transfer exactly to either number. The count of 225 uses the timing of Table 4. The FFI timing of Table 2 puts two more events inside the box (227). No cadence lacks a simple-aperture flux.

**Centroid weighting.** The [offline check](../../scripts/secondary/check.py) bounds the reweighted NFPP. For each of the [five feasible stars](tric/stars.csv) we take the smallest Δχ² across the eight initial [centroid tests](centroid_sensitivity.csv). The minima (46.9, 44.8, 65.5, 93.7 and 87.0) need not come from the same model. Under Gaussian errors each yields a likelihood ratio exp(−Δχ²/2) relative to the target.

The [16 earlier runs](tric/runs_summary.csv) store three individual shares plus a pool of two (Nother). We apply the larger ratio to the pool. The 30 later JSON summaries provide only total NFPP, so the largest ratio applies to the whole total. With raw NFPP n and weighted neighbour sum u the normalized bound is u/(1 − n + u). The largest value across the 46 runs is 1.83 × 10⁻¹⁰ in the eight initial tests. The weighted and conditional FPP agree at the quoted precision.

A common error multiplier f divides Δχ² by f². The maximum bound reaches 0.1% at f = 1.801 in the initial tests. The broad Gaussian at 75% depth gives a bound of 6.44 × 10⁻⁷ at nominal errors and a crossing at 1.437. With the additional 0.07 px uncertainty these become 9.96 × 10⁻⁷ and 1.414. Crossing a bound does not establish that the actual NFPP exceeds the threshold. This sensitivity calculation reuses the measured depth and assumes Gaussian errors without jointly modelling photometry and position.

**Gaia DR4 sensitivity test.** The `run_gaia_*` files repeat the 15 young-star and TIC runs with [an approximate contrast curve](tric/gaia_dr4_contrast.csv). The curve is a monotonic envelope of the [digitised 50% recovery curve](../external/gaia_sensitivity.csv) for G = 13.5–15.5 in [Harrison et al.](https://arxiv.org/abs/2612.03779), rounded and capped at 4 mag. It describes the average DR4 source, uses G magnitudes as TESS magnitudes and is not a measurement of this star. Five seeds with one million draws give:

| Star | FPP without / with the curve | NFPP without / with | Conditional FPP without / with |
|---|---:|---:|---:|
| TIC parameters | 47.7 ± 1.2 / 49.6 ± 1.5% | 45.3 ± 1.0 / 48.8 ± 1.5% | 4.4 ± 0.5 / 1.4 ± 0.2% |
| Young, 0.275 solar masses | 7.5 ± 0.2 / 8.2 ± 0.2% | 7.3 ± 0.2 / 8.1 ± 0.2% | 0.15 ± 0.01 / 0.05% |
| Young, 0.18 solar masses | 6.2 ± 0.1 / 6.8 ± 0.1% | 6.1 ± 0.1 / 6.8 ± 0.1% | 0.10 ± 0.01 / 0.04% |

The curve removes unresolved companions at the target position. The raw probabilities do not improve, because the nearby stars dominate them. Run `python scripts/pix/tric_young.py 1e6 0.001084 1.81 data/pix/tric/gaia_dr4_contrast.csv` with the inputs listed in the README. This test does not validate the candidate.

## 5. Methods summary

*Centroid analysis.* For each of the 41 SPOC 2-min sectors we detrended the PDCSAP flux and the flux-weighted centroids
(MOM_CENTR1/2) with a 0.5-d biweight filter fitted to out-of-transit data, and computed the difference between the mean
centroid during transit (central 80 % of T14) and in a local baseline (1–3 T14 from mid-transit). Uncertainties were
estimated from the baseline scatter and calibrated against the same statistic evaluated at shifted phases. The shifts
were transformed to the sky frame with the local WCS Jacobian and combined with inverse-covariance weights, giving
ΔRA cosδ = −1.8 ± 0.9 mas and ΔDec = −0.8 ± 0.9 mas. To predict the shift expected if the transit occurred on a given
star, we modelled each sector's pixel scene with the TESS PRF models (Gaia DR3 positions propagated to the sector epoch,
fluxes from Gaia photometry) and computed Δc = −D(c_j − c_ap), where D is the fractional dip of the aperture flux and c_j
and c_ap are the flux-weighted centroids, inside the photometric aperture, of star j and of the whole scene. The observed
shifts agree with the on-target prediction (χ² = 76.9 for 82 data points) and reject TIC 375035134, 375035130 and
375035137 as the source at 5.3σ, 5.3σ and 5.9σ (Δχ² = 90, 89 and 103 relative to the target); all other modelled Gaia sources
within 90″ are disfavoured at a nominal ≥ 5σ under the adopted error model and most are too faint to produce the transit. Leaving the source position free confines
it to within 6.3″ of the target (99.7 %). *Difference imaging.* From the 32 TESS-SPOC FFI target-pixel files (sectors 1–69)
we built per-sector out-of-transit minus in-transit images (per-pixel biweight detrending, local baselines, noise from
phase-shifted windows), normalised them by the target flux and stacked them on a common sky grid. The stacked signal peaks
on the target (SNR 7.3), and a joint fit of a single PRF to all per-sector difference images places the source
0.9 ± 1.7″ from the target (Δχ² = 0.3 at the target position), disfavouring the three neighbours by Δχ² = 60–85. *Statistical validation.* We ran TRICERATOPS (Giacalone et al. 2021) on the phase-folded 2-min light curve (10-min
bins), using the SPOC apertures of four sectors, the TIC stellar parameters and no high-resolution imaging, with
N = 10⁶ draws per scenario and ten random seeds. It returns FPP = 0.25 ± 0.03 and NFPP = 0.22 ± 0.02, where the NFPP comes
entirely from scenarios on TIC 375035137, 375035134 and 375035130 (and fainter stars ≥ 18″ away). As a sensitivity check we assumed that
all nearby stars could be excluded, removed their scenarios and renormalised. This gives a conditional FPP of 0.036 ± 0.010 (0.02–0.05 over all setups tried), dominated by a planet orbiting an unresolved
bound companion. This does not meet the usual FPP < 0.015 validation threshold, and the result depends on field-star priors
that are not appropriate for this young, over-luminous star; we therefore do not claim statistical validation.

## 6. Inputs and adopted depths

The [Gaia DR3 query](../../scripts/pix/gaia_query.py) returned [95 sources](gaia_dr3_180as.csv) within 180 arcsec. The PRF models and FFI target pixel files are external inputs. See [fetch_tpf.sh](../../scripts/pix/fetch_tpf.sh) for the latter. The original TRICERATOPS runs used 1084 ppm. The centroid predictions used the in-window depth measured here (1145 ± 86 ppm).

## 7. References

- Giacalone, S., Dressing, C. D., et al. 2021, AJ 161, 24 ([arXiv:2002.00691](https://arxiv.org/abs/2002.00691)) — TRICERATOPS.
- Giacalone, S. & Dressing, C. D. 2020, [ascl:2002.004](https://ascl.net/2002.004) — TRICERATOPS software.
- Parviainen, H. 2015, MNRAS 450, 3233 — PyTransit (used inside TRICERATOPS 1.1.0).
- Stassun, K. G., et al. 2019, AJ 158, 138 — TIC v8; Gaia→TESS magnitude relation (eq. 1).
- Gaia Collaboration, Vallenari, A., et al. 2023, A&A 674, A1 — Gaia DR3.
- Jenkins, J. M., et al. 2016, Proc. SPIE 9913, 99133E — SPOC pipeline.
- Caldwell, D. A., et al. 2020, RNAAS 4, 201 — TESS-SPOC FFI light curves/TPFs (HLSP).
- Twicken, J. D., et al. 2018, PASP 130, 064502 — Kepler Data Validation (centroid & difference-image tests).
- Bryson, S. T., et al. 2013, PASP 125, 889 — centroid/difference-image source identification (Kepler).
- Hippke, M., et al. 2019, AJ 158, 143 — wotan.
- TESS PRF models: MAST `missions/tess/models/prf_fitsfiles` (start_s0001, start_s0004); `TESS_PRF` Python package
  ([K. J. Bell & M. E. Higgins, 2022](https://ascl.net/2207.008), PyPI `tess-prf` 0.1.3).
