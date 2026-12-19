# Transit analysis of TIC 375035131

**Results used in the manuscript.** The collision-free v2 calibration uses 522 phase offsets. The primary two-minute depths are 1091 ± 125 ppm over all sectors and 1039 ± 218 ppm in S87–98 (standardized depths 9.3 and 5.0). The FFI depth is 1006 ± 157 ppm (6.7). See `signif_*_v2.json` and the [unmasked discovery-timing test](../oos/SUMMARY.md).

**Matched masks.** The v2 controls mask up to four trial windows, more than the main measurement. [One window at a time](matched_masks.json) changes the scatter from 125 to 126 ppm over all sectors and from 218 to 233 ppm in S87–98, so the standardized depths become 9.1 and 4.6. For `bw05` they stay at 5.2 and 1.9.

**Stopping rule of the pre-whitening.** It ends when the highest normalized Lomb–Scargle power of a sector is below 0.03 (`thr` in `prewhiten_model`, the same as in the search). Always removing five frequencies (`thr=0`) gives 1064 ± 75 ppm over all sectors and 964, 816, 1536 and 1126 ppm in the four seasons, instead of 1091 and 955, 1056, 1448 and 1039 ppm. The seasons still agree (χ² = 3.0 for 3 degrees of freedom with the empirical errors of Table 2).

**Without Sector 93.** At the fitted FFI timing the other eight later sectors give 806 ± 161 ppm, the weighted mean of the `per_sector` depths in [the v2 file](signif_2min_pw_bw03_ffionly_v2.json). [Measured without this sector](without_s93.json), the controls scatter by 251 ppm around a mean of −45 ppm, so the score is 3.4 ([script](../../scripts/fit/without_s93.py)).

**Gaussian process.** [The fitted hyperparameters](gp_params_2min_ffionly.json) of the 41 sectors are, in order, ln σ, ln P, ln Q0, ln dQ, f, ln σ2, ln ρ2 and ln jitter. The medians of Q0, dQ and f lie at the limits set in `scripts/fit/common.py` (reached in 38, 35 and 26 sectors).

**Orbit and irradiation.** [The derived values](derived.json) include the semimajor axis, insolation and equilibrium temperature of Table 4 for both stellar models.

**Reading the historical notes.** The tables and methods below describe the v1 grouped masks (600 offsets, 8.5 and 4.6 in the two-minute data). Their seasonal noise estimates still enter the transit fits. The v2 files supersede v1 for the detection statistics. The preliminary mask incorporated all sectors, including S87–98. The historical filenames `search` and `ffionly` refer to the two successive masks described in §3.

## Analysis notes

See `scripts/fit/` for the code and `data/fit/` for archived inputs and results. The [README](../../README.md) lists commands for replaying the timing analysis.
Times are BTJD = BJD_TDB − 2457000. "σ_emp" = significance relative to an empirical null (defined in §2).
Everything below is a **planet candidate** analysis; nothing here confirms a planet.

## 0. Original grouped-mask results and transit fit

| Quantity | Value | Source |
|---|---|---|
| Detection, all 41 2-min sectors (box depth, 1.82-h box) | 1091 ± 75 ppm (white); empirical null std 135 ppm → **8.5 σ_emp**; deeper than all 600 null windows | `signif_2min_pw_bw03_ffionly.json` |
| Recurrence, 2-min S87–98 (never searched), timing from fitted FFI ephemeris | box depth 1039 ppm, null std 234 ppm → **4.6 σ_emp**; template amplitude 0.83 ± 0.19 (4.6 σ_emp); deeper than all 600 null windows | `signif_…json`, `oos_pw_bw03_map.json` |
| Timing of S87–98 transits vs. fitted FFI prediction | offset +18 ± 11 min, prediction uncertainty ±25 min → consistent with zero (0.7σ) | `oos_pw_bw03_*.json` |
| fitted FFI ephemeris (S1–69) | P = 3.962035 ± 0.000036 d, T0 = 2160.7757 ± 0.0050 BTJD | `eph_ffionly.json` |
| Transit fit, 2-min (non-grazing, b < 1−k) | P = 3.9620626 ± 0.0000097 d; T0 = 2560.94480 ± 0.00232 BTJD; k = 0.0335 +0.0025 / −0.0021; b = 0.50 +0.30 / −0.33; ρ⋆ = 1.99 +1.05 / −1.29 g cm⁻³; T14 = 2.32 +0.17 / −0.13 h; depth = 1225 +134 / −128 ppm | `fit_2min_pw_bw03_all_null_ng.json` |
| Rp for illustration (k only, non-grazing) | 1.58 +0.12/−0.10 R⊕ × (R⋆ / 0.431 R☉) — k uncertainty only; R⋆ uncertainty and the grazing alternative (§4) not included | `post_2min_pw_bw03_all_null_ng.npz` |
| Odd/even, secondary | odd − even = +32 ± 270 ppm (0.1σ); phase-0.5 depth 16 ± 134 ppm; no dip > 390 ppm at any phase 0.06–0.94 | `signif_2min_pw_bw03_ffionly.json` |
| **Main caveat** | transit shape weakly constrained: a V-shaped grazing solution (k ≈ 0.15–0.22, b ≈ 1.1) is disfavoured by only Δln posterior ≈ 2.5 (all data) and fits S1–69 alone equally well | `grazing_check.log` |

## 1. Light-curve preparation (`common.py`, `prep.py`)

Data: SPOC 2-min PDCSAP, 41 sectors (1–13, 27, 29–37, 39, 62–69, 87, 89, 90, 93–98), QUALITY == 0, finite flux:
643,713 points, each sector normalised by its median. (PDCSAP is already corrected for crowding, CROWDSAP 0.69–0.90.)

**Masking.** Before detrending, windows centred on the predicted transits *and* on phase 0.5 were excluded from the trend
fit (the trend is interpolated/predicted across them). The final mask uses the fitted FFI ephemeris (§3)
with per-epoch half-width 0.75·T14 + 3·σ_pred(n) (T14 = 2.27 h from an all-sector trapezoid fit, σ_pred(n) = propagated uncertainty at
epoch n = 7–27 min), i.e. 2.1–3.0 h. Outliers/flares: symmetric 5σ (robust, MAD-based) clip on the residuals, then the
trend is refitted without the rejected points (2 iterations).

**Three detrendings compared** (out-of-transit residual statistics only; `detrend_stats_2min_ffionly.json`):

| method | description | per-point σ (median) | 1-h binned rms | β (1–2 h, out-of-mask; std / MAD) | masked-null std / white (box statistic) | points clipped |
|---|---|---|---|---|---|---|
| `bw05` | transit-masked biweight, window 0.5 d (the earlier pipeline) | 8564 ppm | 3143 ppm | 2.41 / 2.4 | 2.60 | 725 |
| **`pw_bw03` (primary)** | per-sector Lomb–Scargle prewhitening (0.5–20 d⁻¹, up to 5 frequencies × 3 harmonics, joint linear LSQ, mask excluded), then transit-masked biweight window 0.3 d | 8051 ppm | 1620 ppm | **1.26 / 1.08** | **1.81** | 790 (0.12 %) |
| `gp` | celerite2 RotationTerm + SHOTerm (ρ ≥ 0.3 d) GP per sector, hyper-parameters fitted to 10-min-binned out-of-mask data, conditional mean predicted into the masks | 7941 ppm | 987 ppm | 0.70 / 0.6 | 2.32 | 529 |

The point-to-point white-noise floor is the same for all (≈ 8000 ppm per 2-min point). **Choice of primary:** `pw_bw03`,
decided on out-of-transit statistics only: it has (i) the smallest red noise *in prediction mode* — the scatter of the
in-window box depth when random null windows are masked and interpolated exactly like the transit (1.81× white vs. 2.32×
and 2.60×), and (ii) β ≥ 1 on unmasked residuals. The GP's β < 1 means it absorbs hour-scale structure at unmasked points
(over-fitting), so its out-of-mask β is not comparable; in prediction mode it is worse than `pw_bw03`. (A preliminary run of the same comparison with the preliminary all-sector mask,
`signif_2min_*_search_prelim.json`, gave the same ranking. That run also printed the transit depths, so the choice was
not made blind; but the criterion itself uses only out-of-transit quantities, and the primary method is the only one
whose out-of-mask β is close to, and not below, 1.)

Prepared data (reusable): `lc_2min_<method>_ffionly.npz` and `lc_ffi_<method>_ffionly.npz` with keys `t` (BTJD), `f`
(F/trend − 1), `err` (per-sector robust σ of out-of-mask residuals, **not** β-inflated), `sector`, `masked`
(inside the transit/phase-0.5 mask). Primary = `lc_2min_pw_bw03_ffionly.npz`.

**Depth systematics check (box depth, all 41 sectors, white errors ±75 ppm):** pw_bw03 1091, bw05 1028, gp 1023 ppm.
After subtracting each method's null mean (see §2): 1151, 1104, 1072 ppm. Spread between detrendings ≈ 70 ppm (≈ 0.5σ_emp).

## 2. Detection significance (`signif.py`)

Statistic: inverse-variance weighted mean flux deficit inside a box of full width 0.8·T14 = 1.82 h centred on the
predicted mid-transit times (fitted FFI ephemeris), weights = 1/σ_sector². White error from the weights.
**Empirical null:** 600 phase offsets uniformly in 0.06–0.94 (excluding |φ − 0.5| < 0.05). For *each* offset the whole
detrending was redone with that window masked (4 offsets per run, ~0.22 apart in phase, plus the transit and phase-0.5
masks). Some grouped masks overlap in v1, motivating the v2 calibration. (The earlier analysis did not re-mask the null
windows; this matters because a trend fitted through a window partly absorbs a dip there.) σ_emp = (depth − null mean)/null std.
Adjacent offsets overlap. About 41 box widths fit in the sampled phase range, giving only a rough
rank resolution of 1/42 ≈ 0.024. Standardized depths do not imply calibrated Gaussian tail probabilities.
The null mean is slightly negative (−44 to −73 ppm): residuals are skewed positive (flare tails survive the 5σ clip), so a
box mean sits slightly above the robust trend; the same bias applies to the transit window.

Primary (`pw_bw03`), 2-min:

| subset | n transits (with data in box) | depth ± white [ppm] | null std [ppm] (×white) | null mean | σ_emp | max null [ppm] | p (600 nulls) |
|---|---|---|---|---|---|---|---|
| all 41 sectors | 227 | 1091 ± 75 | 135 (1.81) | −60 | **8.5** | 385 | < 1/601 |
| S1–13 (2018–19) | 69 | 955 ± 135 | 208 (1.54) | −57 | 4.9 | 513 | < 1/601 |
| S27–39 (2020–21) | 59 | 1056 ± 142 | 234 (1.65) | −73 | 4.8 | 539 | < 1/601 |
| S62–69 (2023) | 41 | 1448 ± 176 | 395 (2.24) | −68 | 3.8 | 990 | < 1/601 |
| S87–98 (2024–26, retrospective) | 58 | 1039 ± 152 | 234 (1.54) | −44 | **4.6** | 969 (φ = 0.432) | < 1/601 |
| S1–69 (2-min, in-sample) | 169 | 1108 ± 86 | 176 (2.05) | −65 | 6.7 | 427 | < 1/601 |
| FFI S1–69 (TESS-SPOC, same detrending) | 167 | 1006 ± 88 | 158 (1.79) | −44 | 6.7 | 297 | < 1/601 |

Per-season depths are mutually consistent: weighted mean 1054 ppm, χ² = 1.2 for 3 d.o.f. (null std as errors).
Note for S87–98: the largest null window there (969 ppm at φ = 0.432) is almost as deep as the transit window, i.e.
a stand-alone discovery in S87–98 would be ambiguous. This retrospective comparison tests recurrence at fixed times.
The same φ ≈ 0.43 feature is the overall scan maximum in all three detrendings (385 ppm all-data, coming
mostly from S87–98 and is absent in S1–69), so it is treated as noise/systematics; it is not at phase 0.5.

Other detrendings (systematics check, all 41 sectors): bw05 1028 ± 79 ppm, null std 205 (2.60×) → 5.4 σ_emp;
gp 1023 ± 74 ppm, null std 171 (2.32×) → 6.3 σ_emp. In S87–98: bw05 2.0 σ_emp, gp 2.3 σ_emp (these detrendings leave
2–3× more red noise, see §1).

**Odd/even** (box depths; errors = null std of (odd − even) computed at the 600 null phases):
primary all sectors: odd 1107 ± 106 (white), even 1075 ± 105 → odd − even = +32 ± 270 ppm (0.1σ, p = 0.87);
S87–98: −175 ± 758 ppm (−0.2σ); S1–69: +97 ± 287 (0.3σ). bw05: −262 ± 388 (−0.6σ). **gp: +769 ± 363 (2.6σ, p = 0.003)**.
The three detrendings disagree on odd/even by more than their quoted errors (consecutive transits advance by 0.269 rotation
cycles since P ≈ 4.269 P_rot, and two-transit same-parity steps advance by 0.538 cycles since 2P ≈ 8.538 P_rot, while in
Sectors 94–97 the dominant half-period harmonic advances by 0.538 cycles per transit), so the odd/even test is limited by detrending systematics; the
primary detrending shows no odd/even difference, the GP shows a 2.6σ one. Report both. QLP gives −493 ± 228 ppm with white errors. The same contrast at its 266 shifted phases scatters by 478 ppm ([log](../qlp/qlp375_null_ffieph.log)), so it is an ordinary fluctuation (−1.0σ).

**Secondary eclipse** (circular orbit, box of the same duration at φ = 0.5): 16 ± 74 ppm (white), ±134 ppm with the null
scaling → no detection; 2σ upper limit ≈ 290 ppm. Max over 0.45 ≤ φ ≤ 0.55: 246 ppm (φ = 0.548).
**Eccentric orbits:** maximum box depth over all phases 0.06–0.94 (same duration assumed): 385 ppm at φ = 0.432
(3.3 σ_emp, but this is just the largest of ≈ 41 independent windows, i.e. the tail of the null itself). No secondary
eclipse deeper than ≈ 390 ppm (for an eclipse duration ≈ T14) at any phase.

## 3. Fitted timing and retrospective recurrence test (`eph_ffi.py`, `oos.py`)

**Initial mask.** `refine_seed.py` reproduces the preliminary BLS refinement on all 41 two-minute sectors. Its rounded period (3.962064 d), central epoch (2291.5220 BTJD) and peak half-width (0.000038 d) enter `common.py` with an adopted epoch scale of 0.003 d and a 2.27 h duration. These define the historical `search` mask. The FFI fit uses uniform timing priors centred on that period and 2160.773888 BTJD (33 cycles earlier), with half-widths 0.01 d and 0.1 d. The resulting timing defines the `ffionly` mask.

**Fitted FFI ephemeris** (TESS-SPOC FFI fluxes S1–69, detrended with `pw_bw03` using the
initial mask; 12,265 points within ±0.35 d of transits; model = batman, circular, Claret LD prior,
integrated over the 30-min (S1–13) / 10-min (S27–69) exposures; errors inflated by the per-season empirical-null factor
1.72 / 1.39 / 2.15; emcee, 40 walkers × 40,000 steps):
- **P = 3.9620350 ± 0.0000360 d, T0 = 2160.77567 ± 0.00504 BTJD** (= BJD_TDB 2459160.77567; reference epoch chosen near
  the weighted centre of the FFI data; corr(P, T0) = 0.14). τ(P), τ(T0) ≈ 300–330 steps → > 120 τ (converged for P, T0).
  The shape parameters of this FFI fit did **not** converge (τ ≈ 2000–2400 for k, b, ρ: grazing tail) and are not used.
- Diagnostic bootstrap over transit epochs (300 resamplings, fixed LD, zero jitter, uncached likelihood): σ_P = 0.0000246 d and σ_T0 = 0.00394 d.
  Each draw uses its own resampled measurements. The published timing errors and covariance come from MCMC.
- Propagated to S87–98 (epochs 380–476 from T0): **σ(T_c) = 22–27 min** (median 25 min).
- For comparison, the all-data 2-min fit period (§4) is 3.962063 d, i.e. 0.8σ_P from the fitted FFI value.

**Test in SPOC 2-min S87–98** (never used in the search; detrended with the retrospective FFI mask):
the transit shape was fixed from the batman fit to the 2-min **S1–69** data (`fit_2min_pw_bw03_S1-69_null.json`).
That posterior is bimodal (see §4 caveat), so two templates were used: (a) its highest-scoring stored grazing sample (a
V-shaped solution: k = 0.162, b = 1.11, T14 = 3.33 h, depth 1446 ppm) and (b) its best non-grazing sample (k = 0.0326,
b = 0.63, T14 = 2.32 h, depth 1135 ppm); the two stored samples differ by 0.27 in log posterior. The separately optimized non-grazing mode leads by 0.59. The historical filename suffix `_map` identifies the highest-scoring stored draw, which happens to be grazing in this chain. Figure 5b selects each geometry explicitly.

| test (S87–98) | template (a) grazing | template (b) non-grazing |
|---|---|---|
| amplitude A at predicted times (A = 1 means S1–69 depth) | 0.83 ± 0.12 (white), ± 0.18 (×β = 1.54) | 0.86 ± 0.13, ± 0.20 |
| empirical null of A (600 masked windows): mean / std / max | −0.04 / 0.19 / 0.72 | −0.04 / 0.21 / 0.80 |
| σ_emp, p | 4.6, < 1/601 | 4.3, < 1/601 |
| zero-free-parameter prediction: Δχ² (no transit − prediction), white / β-scaled | 48.7 / 20.5 (null max 34.1 white) | 41.2 / 17.3 (null max 36.4) |
| common time offset (A free): best Δt, 68 % range (β-scaled profile) | +18.5 min [+8.5, +29.5] | +17.5 min [+14.0, +22.0] |

The paper quotes the standard deviations of this empirical null as errors, 0.83 ± 0.19 and 0.86 ± 0.21.

The time offset is consistent with zero given the prediction uncertainty (18 min vs. σ_pred ≈ 25 min; 0.7σ combined
with the measurement error), and its size matches the small difference between the fitted FFI and all-data periods.
Box-depth version of the same test (§2): 1039 ± 152 (white) ppm, 4.6 σ_emp. The S87–98 depth (≈ 0.83–0.86 of the S1–69
template) is consistent with S1–69 within 1σ.

## 4. Transit fit (`fitlib.py`, `tmodel.py`, `fit2min.py`)

Model: batman (Kreidberg 2015), quadratic limb darkening, **circular orbit**, evaluated on a 24-s grid in time from
mid-transit and integrated exactly over the 2-min exposure (boxcar), strictly periodic (no TTVs). Data: primary detrended
2-min light curve, points within ±0.35 d of each transit (112,672 points, 248 epochs).
Free parameters and priors: P and T0 (uniform within ±0.0001 d and ±0.02 d of the fitted FFI prediction, T0 near the weighted centre,
BTJD ≈ 2560.94, which makes corr(P, T0) ≈ 0); k = Rp/R⋆ ∈ (0.003, 0.3); b uniform in [0, 1 + k);
total duration T14 as the sampling parameter, with the Jacobian included so that the prior is **uniform in log10 ρ⋆**
over (−2, 2.5) [g cm⁻³] (and T14 < 6 h); q1, q2 ∈ (0, 1) (Kipping 2013) with Gaussian priors on u1, u2 centred on the
Claret (2017) TESS values (mean of the PHOENIX "q" and "r" LSM entries for Teff = 3200–3300 K, log g = 4.5–5.0, Z = 0:
u1 = 0.145, u2 = 0.486; σ = 0.1 each); flux offset f0; jitter s added in quadrature.
**Correlated noise:** per-point errors = per-sector robust σ × β_season, with β_season = (empirical-null std)/(white error)
of the in-transit box statistic (§2): 1.54 (S1–13), 1.65 (S27–39), 2.24 (S62–69), 1.54 (S87–98). The conventional
time-averaging β of the out-of-mask residuals (Pont et al. 2006; Winn et al. 2008), averaged over 60–120-min bins, is
**β = 1.26** (std-based; 1.08 MAD-based; 1.25–1.27 at each bin size), so the adopted inflation is the more conservative
one. With β = 1.26 instead, uncertainties would shrink by ≈ 1.2–1.8×. The fitted jitter is consistent with zero
(s = 33 +35/−23 ppm), as expected after inflation.
Sampler: emcee, 40 walkers, moves = DE 0.7 / DE-snooker 0.1 / stretch 0.2, 6 processes; burn-in 5 τ_max, thinning τ_max/2.

**Result 1 — full posterior (b up to 1 + k): NOT converged for the shape parameters.** After 40,000 steps
τ(P) = 256, τ(T0) = 180, τ(q1, q2, f0, s) ≈ 110–120 (> 150 τ: fine), but τ(k) = 1856, τ(T14) = 1376, τ(b) = 976 and still
rising: the chain hops between a flat-bottomed solution (k ≈ 0.034, b ≈ 0.5) and a V-shaped **grazing** family
(b > 1 − k, k up to ≈ 0.2), which contained 17 % of the samples. The relative weight of the two families is therefore
not reliable. Direct optimisation (`grazing_check.log`, superseded by section 9b): best grazing solution (k = 0.15–0.22, b = 1.11–1.18,
T14 ≈ 3.1 h) is worse than the best non-grazing one by Δln posterior ≈ 2.5 (Δχ² ≈ 5 with the β-inflated errors; it
would be ≈ 2.4–5× larger with white-noise errors, which these data do not have) — a mild, not decisive, preference. For the 2-min S1–69 data alone the two are equal
(Δln L = 0.4), and the S1–69 MCMC was dominated (70 %) by grazing solutions (τ ≈ 1100 after 30,000 steps; not converged).
Full-posterior values (medians, 68 %; for reference only): P = 3.9620617 ± 0.0000110 d, T0 = 2560.94461 +0.00269/−0.00241
BTJD, k = 0.0340 +0.0133/−0.0025 (97.5 % = 0.205), b = 0.57 +0.41/−0.36, model depth 1251 ± 142 ppm, T14 = 2.35 +0.51/−0.15 h.
The ephemeris and the transit depth are robust to the mode (they agree between the families); k, b, ρ⋆, a/R⋆ are not.

**Result 2 — conditional on a non-grazing geometry (prior b < 1 − k)** (`fit_2min_pw_bw03_all_null_ng.json`;
these are the values to use for a planet radius *if* the transit is not grazing):

| parameter | median +/− 68 % |
|---|---|
| P [d] | 3.9620626 +0.0000097 / −0.0000091 |
| T0 [BTJD], reference epoch | 2560.94480 +0.00232 / −0.00212 |
| T0 propagated to epoch near BTJD 2291.52 [BTJD] | 2291.52451 +0.00247 / −0.00222 |
| k = Rp/R⋆ | 0.0335 +0.0025 / −0.0021 |
| b | 0.50 +0.30 / −0.33 |
| ρ⋆ [g cm⁻³] (circular) | 1.99 +1.05 / −1.29 |
| a/R⋆ | 11.82 +1.80 / −3.49 |
| i [deg] | 87.59 +1.69 / −3.03 |
| T14 [h] | 2.324 +0.171 / −0.127 |
| T23 [h] | 2.080 +0.126 / −0.172 |
| ingress/egress duration [min] | 5.9 +6.9 / −1.4 |
| model depth at mid-transit [ppm] | 1225 +134 / −128 |
| k² [ppm] | 1123 +175 / −137 |
| q1 | 0.41 +0.18 / −0.14 |
| q2 | 0.12 +0.05 / −0.06 |
| u1 | 0.15 +0.09 / −0.08 |
| u2 | 0.49 +0.10 / −0.09 |
| jitter [ppm] | 34 +36 / −24 |
| flux offset f0 [ppm] | 88 +42 / −41 |

Convergence: 14000 steps × 40 walkers, τ_max = 105 (133 τ_max; τ changed < 5 % between the last two checks: True), burn-in 525, thin 52, 10360 samples; acceptance 0.25; corr(P, T0) = -0.07. 95 % intervals: k [0.0294, 0.0398], b [0.03, 0.92], ρ⋆ [0.20, 3.81] g cm⁻³.

T0 propagated to the epoch nearest the earlier reference (BTJD 2291.52): see table; earlier value 2291.52385 ± 0.0016.
Posterior samples for re-computing Rp, a, S with any R⋆, M⋆: `post_2min_pw_bw03_all_null_ng.npz` (conditional,
non-grazing) and `post_2min_pw_bw03_all_null.npz` (full, not converged) — keys `k, b, rho (g/cm³), aR, inc (deg), T14_h,
T23_h, Tingress_min, depth_ppm, k2_ppm, u1, u2, q1, q2, P, T0, f0, jit, log10rho, lnp`.
Corner plot (`fig_corner.pdf`) shows the conditional (non-grazing) posterior.

## 5. FFI depth consistency (`fitffi_k.py`)

Geometry fixed at the medians of the 2-min conditional (non-grazing) fit: P = 3.9620626, T0 = 2560.94480, b = 0.50, log10 ρ⋆ = 0.30, q1 = 0.41, q2 = 0.12. Free: k, f0, jitter. TESS-SPOC FFI light curve detrended like the 2-min data (retrospective FFI mask); model integrated over 30-min (S1–13) or 10-min (S27–69) exposures (exact boxcar on a 24-s grid, equivalent to supersampling); errors × per-season null factor S1-13 1.70, S27-39 1.38, S62-69 2.16.

| FFI subset | k | model depth [ppm] | converged |
|---|---|---|---|
| S1-69 | 0.0327 +0.0021 / −0.0022 | 1194 +157 / −154 | True |
| S1-13 | 0.0334 +0.0034 / −0.0037 | 1246 +267 / −260 | True |
| S27-69 | 0.0321 +0.0025 / −0.0027 | 1156 +187 / −189 | True |

2-min (all sectors, same geometry family): k = 0.0335 +0.0025 / −0.0021. The FFI and 2-min values agree (both fluxes are corrected for crowding by their pipelines; the FFI S1–69 and 2-min S1–69 data cover the same transits, so this is a check of pipeline/aperture dilution and detrending, not an independent detection).

## 6. Injection–recovery (`injrec.py`)

Original search code (`search_orig.py`, an unmodified copy of `$R/code/search.py`, function `run`) applied to the FFI light curve (S1–69) after removing the candidate's in-transit points (±1.5 T14), with batman transits injected (R⋆ = 0.43 R☉, M⋆ = 0.42 M☉ for a/R⋆ of the random set; quadratic LD u = 0.15, 0.49; integrated over the exposure). Recovered = a search peak with SDE ≥ 9 and |P_rec/P_inj − 1| < 0.01 (or at P/2, 2P).

Random set: P log-uniform 1–20 d, Rp uniform 0.8–3 R⊕, b uniform 0–0.9, random phase: **52 % recovered (34/66)**.

| Rp [R⊕] \ P [d] | 1–3 | 3–7 | 7–20 |
|---|---|---|---|
| 0.8–1.5 | 0/6 | 0/7 | 0/7 |
| 1.5–2.2 | 10/11 | 3/3 | 0/6 |
| 2.2–3.0 | 8/8 | 6/6 | 7/12 |

Candidate-like set (P = 3.962056 d, k and a/R⋆ from the 2-min non-grazing fit, i.e. Rp = 1.57 R⊕ for R⋆ = 0.43 R☉, k² = 1123 ppm, same duration as observed; random phase 0.15–0.85): **89 % recovered (16/18)**. Of the 18 injections, 10 also met both survey SDE and SNR thresholds at an accepted period or harmonic.
3 of the 16 recoveries were at P/2 (1.981 d), which the criterion counts; recovered SDE 9.3–16.3 (median 12.2), cf. SDE = 11.8 of the real signal in the blind search. The 2 misses had the 1.26-d peak (SDE 8.6–8.8) as the top peak, as did 33 of all 34 non-recoveries. It was earlier labelled a systematic without a dedicated test; see [the later-sector check](../oos/SUMMARY.md).
Small numbers (binomial 68 % intervals roughly ±6 % for 52 % of 66 and +6/−12 % for 16/18); the search's own per-star detrending and SDE threshold were used unchanged. 84 injections, ≈ 12 min on 6 cores (fewer than the 150 suggested, to stay within the time budget).

## 7. Figures (`figs.py`)

- `paper/figures/fig_transit.pdf` — (a) SPOC 2-min data of all 41 sectors phase-folded on the fitted ephemeris
  (individual 2-min points in grey, 15-min bins in blue with errors from the in-bin scatter), model with the median
  parameters of the non-grazing conditional fit (red), and residuals; (b) TESS-SPOC FFI data (S1–69) folded on the same ephemeris (30-min bins) with the same model
  integrated over 10-min (solid) and 30-min (dashed) exposures — the FFI data were not used to fit this model.
  Fluxes in ppm relative to the out-of-transit level (the fitted offset f0 is removed).
- `paper/figures/fig_epochs.pdf` — (a) in-transit box depth per observing season (2-min, circles; later sectors S87–98,
  orange diamond; FFI for the same transits, open grey squares) with empirical (null-std) errors; dashed line and band:
  all-sector depth ± 1σ_emp. (b) S87–98 2-min data alone folded on the fitted FFI ephemeris (20-min bins) with the
  predicted transit (no free parameters): S1–69 best-fit shape (solid) and best non-grazing shape (dashed); the shaded
  band is the ±1σ uncertainty of the predicted mid-transit time. (c) box depths for all sectors and S87–98: total,
  odd, even, and at phase 0.5 (errors = white × null-scaling factor); dashed line: all-sector depth.
- `paper/figures/fig_corner.pdf` — posterior of k, b, ρ⋆, q1, q2 from the 2-min fit conditional on b < 1 − k (appendix;
  the unconditional posterior additionally has the grazing tail to k ≈ 0.2, b ≈ 1.2 described in §4).

## 7b. Original analysis outputs (a subset is archived under `data/fit/`)

- Prepared light curves: `lc_2min_{pw_bw03,bw05,gp}_ffionly.npz`, `lc_ffi_{pw_bw03,bw05,gp}_ffionly.npz` (final, retrospective FFI
  mask). The `*_search.npz` series uses the preliminary all-sector mask (used for the fitted FFI ephemeris and the preliminary
  comparison). Detrending statistics: `detrend_stats_{2min,ffi}_{ffionly,search}.json`; GP hyper-parameters `gp_params_*.json`.
- Significance and nulls: `signif_{2min,ffi}_<method>_ffionly.json` (+ `.log`), null depths per offset `null_*.npz`.
- Ephemeris: `eph_ffionly.json`, `eph_ffi.log`, `chain_ffi_eph.npz`, `boot_ffi_eph.npy`.
- Out-of-sample: `oos_pw_bw03_{map,nongrazing}.json`, scans `oos_scan_*_{map,nongrazing}.npz`, nulls `oos_null_*.npz`
  (`oos_pw_bw03_mediantemplate.json` = superseded first run with a median-of-marginals template; not to be used).
- Transit fits: `fit_2min_pw_bw03_all_null_ng.{json,log}` + `post_2min_pw_bw03_all_null_ng.npz` (adopted, conditional
  non-grazing); `fit_2min_pw_bw03_all_null.{json,log}` + `post_…_all_null.npz` (full posterior, not converged);
  `fit_2min_pw_bw03_S1-69_null.*` (S1–69 only, not converged, template source); `quick_*` = superseded 6,000-step run;
  `grazing_check.log` (grazing vs non-grazing optimisation). FFI depth check: `fit_ffi_k_pw_bw03.json`.
- Injection–recovery: `injrec.jsonl`, `injrec_summary.json`.
- PNG previews of the paper figures: `fig_transit.png`, `fig_epochs.png`.

## 8. Historical methods summary (grouped masks)

*Light curves and detrending.* We used the SPOC 2-min PDCSAP light curves of all 41 sectors in which TIC 375035131
was observed at 2-min cadence (Sectors 1–13, 27, 29–37, 39, 62–69, 87, 89, 90, 93–98), keeping cadences with
QUALITY = 0 and normalising each sector by its median. Stellar variability (P_rot = 0.928 d) was removed sector by sector
by iterative Lomb–Scargle prewhitening (0.5–20 d⁻¹; at most five frequencies, each with three harmonics, fitted jointly
by linear least squares), followed by a biweight filter with a 0.3-d window (wotan; Hippke et al. 2019). Both steps were
fitted only to data outside windows centred on the predicted transits and on orbital phase 0.5 (half-width
0.75 T14 plus three times the propagated uncertainty of the fitted FFI ephemeris, i.e. 2.1–3.0 h); the trend was
interpolated across these windows. Points deviating by more than 5σ (robust) in either direction were rejected and the
trend refitted (two iterations; 0.12 % of points). Two alternative detrendings, a 0.5-d biweight without prewhitening and
a celerite2 Gaussian process (rotation plus damped-oscillator kernel), served as systematics checks; the primary method
was chosen on out-of-transit noise statistics only (lowest red noise when random windows are masked and interpolated like
the transit window).
*Detection significance.* The detection statistic is the inverse-variance-weighted mean flux deficit in a 1.82-h box
(0.8 T14) centred on the predicted mid-transit times. Its null distribution was built from 600 trial phase offsets
(0.06–0.94, excluding 0.45–0.55); for every trial the whole detrending was repeated with the trial windows masked
in groups as described in §2. We quote σ_emp = (D − ⟨D_null⟩)/std(D_null). The 600 trials cover only ≈ 41
box widths, limiting the resolution of the rank comparison.
*Ephemeris and recurrence.* We fitted the TESS-SPOC FFI fluxes of Sectors 1–69 using the all-sector initial mask (§3)
and a batman model integrated over the 30-min or 10-min exposures, sampled with emcee.
We inflated per-point errors by the ratio of empirical-null scatter to white-noise error in each observing season.
We propagated the fitted ephemeris and MCMC covariance
to Sectors 87–98, whose 2-min data were excluded from the discovery search. The transit amplitude, a common time offset, and the
χ² improvement of the parameter-free prediction were measured there with the transit shape fixed from a fit to the 2-min
data of Sectors 1–69; each statistic was calibrated with the same 600 masked null windows.
*Transit fit.* We fitted the 2-min data within ±0.35 d of each transit with batman (circular orbit, quadratic limb
darkening, model integrated over the 2-min exposure) and emcee (40 walkers; differential-evolution, snooker and stretch
moves). Free parameters: P, T0 (reference epoch near the weighted centre of the data), k = Rp/R⋆ (uniform 0.003–0.3),
b (uniform in [0, 1 + k)), the transit duration (sampled with a Jacobian so that the prior is uniform in log ρ⋆ between
0.01 and 300 g cm⁻³), q1 and q2 (Kipping 2013) with Gaussian priors (σ = 0.1) on u1, u2 centred on the Claret (2017) TESS
values for Teff = 3200–3300 K and log g = 4.5–5.0 (u1 = 0.145, u2 = 0.486), a flux offset and a jitter term. Per-point
errors were the per-sector robust scatter multiplied by the season's ratio of empirical-null to white-noise error
(1.54–2.24), which is larger than the conventional time-averaging factor β = 1.26 of the out-of-transit residuals on
1–2-h time scales (Pont et al. 2006; Winn et al. 2008). Because the shape parameters do not converge when grazing
geometries are allowed (the chain alternates between a flat-bottomed and a V-shaped grazing family), we report the
ephemeris and shape in Table 4 from the fit conditional on b < 1 − k (converged, > 50 autocorrelation
times). The FFI data were fitted for k alone with the geometry fixed at the 2-min solution as a depth consistency check.

## 9. Caveats / what could not be checked

1. **Transit shape / radius.** A grazing, V-shaped configuration (b ≈ 1.1, k ≈ 0.15–0.22, i.e. a companion of
   ~7–10 R⊕ or larger for R⋆ = 0.43 R☉) is disfavoured by only Δln posterior ≈ 2.5 with all data and not at all with S1–69 alone.
   The non-grazing k (and hence any planet radius) is conditional on assuming a non-grazing transit. This matters for the
   false-positive discussion (a grazing eclipsing companion). Higher-precision or multi-colour photometry could resolve it.
2. **MCMC convergence.** Full-posterior fit: P, T0, depth, LD, f0, jitter converged; k, b, T14, ρ⋆ not (τ still rising,
   22 τ_max after 40,000 steps). S1–69 2-min fit and FFI timing fit: shape parameters not converged (used only for a
   template and for P, T0 respectively). Conditional non-grazing fit: see §4.
3. **Error inflation.** Uncertainties use the empirical-null scaling (1.54–2.24), larger than the out-of-mask β = 1.26.
   This is a deliberate conservative choice; with β = 1.26 the uncertainties would be 1.2–1.8× smaller.
4. **Null distribution.** The 600 overlapping offsets cover about 41 box widths.
   The largest null windows reach 2.7–4.3 σ_emp. These standardized values do not calibrate the tails.
5. **Odd/even** is detrending-dependent: no difference with the primary detrending (0.1σ) or the 0.5-d biweight (−0.6σ),
   but 2.6σ (p = 0.003 from its own null) with the GP detrending. The GP leaves more red noise in prediction mode; still,
   this is not a clean pass in every detrending and should be stated.
6. **φ ≈ 0.43 feature.** In S87–98 a null window at φ = 0.432 is 969 ppm deep (almost as deep as the transit there); it is
   absent in S1–69 and away from phase 0.5. We treat it as noise or systematics.
   The S87–98 analysis tests recurrence after the later data had been inspected.
7. **Depth zero point.** Box depths are relative to the robust (biweight) baseline; residuals are skewed by flare tails,
   giving a −44 to −73 ppm null mean. σ_emp subtracts it; raw depths in the tables do not. The batman fit has a free offset
   f0 (+91 ppm, i.e. the mean out-of-transit level sits above the robust trend), so model depths (1250 ppm) are larger
   than the box depths (≈ 1090 ppm): the box also covers part of ingress/egress and is limb-darkening averaged.
8. **Dilution.** PDCSAP and TESS-SPOC fluxes are corrected for known TIC contaminants (CROWDSAP 0.70–0.90); an unresolved
   companion would make the true depth (and k) larger.
9. **Circular orbit assumed** for ρ⋆ and a/R⋆; the secondary-eclipse limits assume an eclipse duration ≈ T14.
10. **Earlier values (previous session, 2026-12-09) vs. now:** depth 1084 ± 118 ppm (trapezoid) vs. box 1091 ± 135 (σ_emp-scaled) and model
    depth 1251 ± 142 ppm; P 3.962060 ± 0.000007 vs. 3.962062 ± 0.000011 d; T0(2291) 2291.52385 ± 0.0016 vs.
    2291.5244 +0.0030/−0.0025 BTJD; significance 8.6σ (unmasked null, 0.5-d biweight) vs. 8.5 σ_emp (masked null, primary
    detrending; the 0.5-d biweight gives 5.4 σ_emp with the masked null); S87–98 1021 ± 165 ppm (4.3σ) vs. 1039 ppm
    (4.6 σ_emp). T14 2.27 ± 0.15 h vs. 2.35 h (full) — consistent. The earlier P and T0 uncertainties were smaller
    (least-squares × 1.55); the MCMC ones here are larger and should replace them.

## 9b. Independent rerun, 12 December 2026

All long calculations were repeated in a clean copy (Python 3.12, NumPy 1.26.4, emcee 3.1.6, triceratops 1.1.0, tess-prf 0.1.3).

| Calculation | Outcome |
|---|---|
| Non-grazing fit, new seed 20261212 | converged (129 τ_max); every parameter within 0.04σ of the archived posterior |
| Grazing-allowed fit, new seed | 40,000 steps, not converged (τ(k) = 1688); 34 % grazing samples, against 17 % in the archived chain. The fraction is not reproducible and has no probability meaning |
| Sectors 1–69 fit, new seed | not converged (31 τ_max), as before; medians within 0.14σ |
| FFI timing fit, new seed | P = 3.962037 ± 0.000036 d, T0 = 2160.77535 ± 0.00455 BTJD, within 0.07σ |
| FFI depth fits | depths within 5 ppm |
| Re-detrended nulls (`pw_bw03`, `pw_bw05`, `bw05`, FFI, GP), template tests | identical to rounding |
| 84 injections | same 50 recoveries and the same top peaks |
| Centroids, sensitivity grid, difference images from newly downloaded FFI pixel files | identical |
| QLP from newly downloaded light curves | identical log |
| TRICERATOPS | archived seeds reproduce to 0.0005 in FPP and 0.0007 in conditional FPP. Five new seeds give FPP 0.259 ± 0.021, NFPP 0.228 ± 0.021, conditional FPP 0.040 ± 0.009 |

[alt_models.py](../../scripts/fit/alt_models.py) replaces the one-off `grazing_check.log` ([results](alt_models.json)). From 12 starts per branch, the non-grazing optimum exceeds the grazing one by Δln posterior = 2.6 (all sectors; 2.57–2.61 between library versions) and 0.59 (Sectors 1–69); the older log gives 2.54 and 0.43. The best grazing solution has k = 0.044, b = 0.958 and T14 = 2.88 h. Grazing samples from both long chains span k = 0.06–0.24, b = 1.0–1.2 (16–84 %). The same script fits a diluted equal-component eclipsing binary at 2P: χ² is 4.6 higher than for the non-grazing planet with the same number of free parameters (4.7 with the stellar density fixed at 5.6 g/cm³).

The free fit gives a 3.67 h eclipse with a pair contributing 0.33% of the light. The [binary sensitivity checks](binary_checks.json) use the same unbinned data, limb darkening and uncertainties. At the Table 4 timing, keeping the free binary's impact parameter and component density and refitting only the baseline and dilution costs Δχ² = 1.19 relative to the free binary. The earlier 2027 extrapolation of that fit is therefore a poor basis for shortening a run. See the [planning margins](../external/README.md#proposed-observing-runs).

With the light fraction fixed at 10% or 100% and the component density restricted to 2–12 g/cm³, reoptimizing timing, impact parameter, density and baseline gives Δχ² = 12.39 or 34.10 relative to the non-grazing planet. Both solutions reach the lower density boundary. These two examples apply to circular, identical components and do not set a general limit on blend brightness. Reproduce them with `python scripts/fit/alt_models.py --binary-checks local/binary_checks.json` from the repository root using the default fit inputs.

**Second rerun, 13 December 2026.** In the pinned Python 3.13 environment, the four calibrations of Table 2 with 522 comparison windows (`pw_bw03`, `pw_bw05`, `bw05` and FFI) agree with the archive to a relative precision of 10⁻¹¹, the GP row with 600 windows agrees to 10⁻¹⁴, and the QLP log with 266 windows is identical. The FFI timing replay and the discovery search of TIC 375035131 are identical. The searches of TIC 199547573 and TIC 382098683 return the same first peaks. The comparison of alternative models repeats every quoted value. Its grazing test gives Δln posterior = 2.57 against 2.61 in the archive, because the optimum is flat. The survey of 1,673 stars and the long chains were not repeated that day.

## 10. Literature relied on

- Pont, Zucker & Queloz 2006, MNRAS 373, 231 — red noise in transit photometry.
- Winn et al. 2008, ApJ 683, 1076 — time-averaging β factor.
- Kipping 2013, MNRAS 435, 2152 — q1, q2 limb-darkening parametrisation.
- Claret 2017, A&A 600, A30 — TESS limb-darkening tables (VizieR J/A+A/600/A30, table `tableab`, retrieved from the CfA
  VizieR mirror; file `claret2017_tableab_q.tsv`).
- Kreidberg 2015, PASP 127, 1161 — batman.
- Foreman-Mackey et al. 2013, PASP 125, 306 — emcee; Goodman & Weare 2010, CAMCoS 5, 65 — affine-invariant ensemble
  sampler; ter Braak 2006, Stat. Comput. 16, 239 and ter Braak & Vrugt 2008, Stat. Comput. 18, 435 — differential-evolution
  (and snooker) moves used in the 2-min fit.
- Hippke et al. 2019, AJ 158, 143 — wotan (biweight detrending).
- Foreman-Mackey et al. 2017, AJ 154, 220 — celerite; Foreman-Mackey 2018, RNAAS 2, 31 — celerite2.
- Lomb 1976, Ap&SS 39, 447; Scargle 1982, ApJ 263, 835 — periodogram (astropy implementation).
- Seager & Mallén-Ornelas 2003, ApJ 585, 1038 — stellar density from transit shape; Winn 2010, arXiv:1001.2010 — T14/T23 formulae.
- SPOC/PDC: Jenkins et al. 2016, Proc. SPIE 9913, 99133E; Smith et al. 2012, PASP 124, 1000; Stumpe et al. 2012, PASP 124, 985.
  TESS-SPOC FFI light curves: Caldwell et al. 2020, RNAAS 4, 201.
