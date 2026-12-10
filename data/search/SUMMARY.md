# Agent D (`search`) — search description, funnel, TOI-700 validation, weaker signals, prior-knowledge check

All paths below are relative to `W/analysis/` (W = workspace). Scripts: `scripts/search/`, outputs: `out/search/`.
Python = old venv (numpy 1.26, wotan, numba), run on CPU core 11 only. Date of all checks: **2026-12-10**.

## 0. Things the paper team must know (corrections to earlier statements)

1. **"Sectors 1–69 only" is not true for the whole sample.** The search used every TESS-SPOC FFI sector available
   on MAST for each star, **S1–S86**. The southern-CVZ stars (TIC 375035131, 382098683, TOI-700) happen to have
   data only in S1–S69 because they were not observed in S70–S86. TIC 199547573 (northern) was searched with
   S14–S85 (36 sectors). Verified from the light-curve files (`data_volume.txt`; sector histogram in the log of
   this session).
2. **The sample is not purely M/late-K.** The cuts select on TIC R* < 0.7 R☉ only (no Teff cut). Of the 1,673 stars,
   1,500 (89.7%) have TIC Teff < 4500 K, 165 have 4500–6000 K, 4 have Teff = 31,000–33,000 K (TIC R* 0.13–0.18,
   hot compact stars), 4 have no Teff. Suggested wording: "1,673 dwarfs with TIC R* < 0.7 R☉ (90% with
   Teff < 4500 K, i.e. M and late-K dwarfs)".
3. **QLP light curves from S56 on have no `KSPSAP_FLUX` column** (renamed `DET_FLUX`). Scripts that read only
   `KSPSAP_FLUX` (the old `indep.py`, and `scripts/qlp/qlp375.py` of the QLP agent) **silently drop every QLP sector
   ≥ 56** — for TIC 375035131 this drops S62–69 and the out-of-sample S87–98 (their log lists only 23 sectors,
   S1–39). My `weak.py` uses `KSPSAP_FLUX` if present, else `DET_FLUX`. The QLP-375 numbers should be re-run.
4. **The automated vetting would have rejected TOI-700's planets.** b, c, d pass every per-signal test, but the
   star-level rule "≤ 2 BLS peaks with SDE ≥ 12 on the same star" fails for a 3-planet system
   (`toi700_vet.log`). In the real sample this rule never removed a signal on its own (the 3 signals it flags also
   fail other tests), but it is a real bias against multi-planet systems and must be stated.
5. The **secondary-eclipse test is one-sided** (only a *dimming* at phase 0.5 > 3σ fails). Quasi-sinusoidal
   variability gives a *brightening* at phase 0.5 and passes; 7 such signals reached visual inspection.
6. The old "known TCE" flag in `candidates.py` accepts *any* integer period ratio within 1% (e.g. ratio 174), which
   produces chance matches. Below I use a strict rule (ratio k or 1/k, k = 1..5, within 0.2%).
7. Difference image of TIC 382098683: the off-target feature is **67″ to the N–NW** (ΔRA = −15″, ΔDec = +65″), not
   "65″ S" as written in `VYSLEDKY.md` (checked against `logs/sky382.txt` and `logs/sky_382.png`).
8. TIC 199547573 SPOC 2-min depth: the old value 582 ± 91 ppm (`logs/tm199.txt`, lightkurve default bitmask,
   unmasked detrending) does not reproduce exactly; now 625 ± 69 ppm (unmasked) / 701 ± 78 ppm (transit-masked),
   QUALITY == 0, symmetric 5-MAD clip. Errors are the std of the empirical null.

## 1. Search method (from the code, `scripts/search/search.py` = byte-identical copy of `$R/code/search.py`,
sha256 2d505637…; selection: `sel.py`, `tic.py`, `fetch2.py` (copies in `catalogs/old_session/`); vetting: `vet.py`, `candidates.py`,
`singles.py`, `vet_single.py`)

**Sample selection** (counts re-derived here: `$O/allstars.pkl` → `catalogs/old_session/allstars_n30.csv.gz`, `data/tic_sel.csv`):

| Step | Stars |
|---|---|
| Unique TICs in the TESS-SPOC FFI target lists S1–S86 (MAST HLSP target lists) | 4,044,338 |
| In ≥ 30 sector target lists | 39,507 |
| − known hosts (TOI ∪ CTOI ∪ NASA Exoplanet Archive `ps` hosts; 15,037 TICs, downloaded 2026-12-09 ~19:52 CET) | 38,962 (545 removed) |
| TIC v8 (MAST) R* < 0.7 R☉ (NaN excluded) | 3,458 |
| Tmag < 13.5 | 1,958 |
| contamination ratio < 0.15 (NaN excluded) | 1,673 |
| lumclass ≠ GIANT | 1,673 (no change) |
| Light curves obtained and searched (0 failures) | **1,673** |

Order of the cuts in `fetch2.py` differs (all applied together); the final number is order-independent. Data
actually present: 60,014 star-sectors (27–43 per star, median 35; 2 stars ended with < 30 sectors because some
files were missing), 1.42 × 10⁸ 10-min points, baselines 1,795–1,979 d.

**Data.** TESS-SPOC FFI light curves (HLSP `tess-spoc`, Caldwell et al. 2020), `PDCSAP_FLUX`, `QUALITY == 0`, finite
time/flux/error/centroid; normalised by the sector median and averaged into 10-min bins (native cadences: 30 min
S1–26, 10 min S27–55, 200 s S56+). Centroids `MOM_CENTR1/2` kept for vetting.

**Detrending** (per sector): wotan biweight (Hippke et al. 2019), window = clip(3 × T_c(P = 60 d), 0.5, 1.5) d, where
T_c is the central-transit duration for a circular orbit around a star with the TIC R*, M*; in practice 0.50–0.72 d
(579 stars at the 0.5-d floor), `break_tolerance` 0.4 d. One-sided clip of points > 4 MAD above the median.
**Pre-whitening**: up to 5 times per sector, Lomb–Scargle (0.5–20 d⁻¹, 5 samples/peak); if the highest power ≥ 0.03,
a 3-harmonic sinusoid at that frequency is fitted and subtracted. (This can absorb part of a transit with P < 2 d.)

**BLS** (custom numba code): 10-min data averaged into 30-min bins; weights 1/σ², σ = 1.4826 MAD of the binned flux
per sector. Period grid 0.5–40 d with ΔP/P = T_c(P)/(1.6 T) (T = baseline) — 139k–707k periods per star (median
189k). At each period the data are phase-binned with bin width max(T_c/3, 10 min); boxes of duration
{0.4, 0.7, 1.0, 1.35} × T_c (≥ 0.5 h, ≤ half the bins) are slid over all phases.
**SNR** = −Σ(w f)/√(Σw) over in-box bins (box depth over its white-noise error).
**SDE** = (SNR − running median)/(1.4826 × running MAD), running window min(2001, N/10) periods, MAD floored at half
its global value. The peak is the maximum SDE for 0.52 < P < 38.5 d.
**Iterations**: up to 3; stop if SDE < 9 or if the peak is within 0.3% of an integer multiple/fraction of an earlier
peak; otherwise mask ±1 box duration around each transit of the peak and repeat.
Outcome: 1,841 peaks (1,514 stars 1 iteration, 150 two, 9 three); 232 peaks with SDE ≥ 9; median runtime 34 s/star.

**Single-event search**: on the 10-min detrended data, box widths 1, 1.5, 2, 3, 4, 5 h (≤ window/3),
SES = −Σ(w f)/√(Σw) with per-sector MAD weights; the same on the inverted flux gives a noise reference. Up to 8 events
per star with SES ≥ 7 (separated by > 0.5 d) kept: 4,543 events. Selection (`singles.py`): SES ≥ 10, ≥ 4 points,
SES > 1.6 × max(inverted SES), event time not shared (0.3-d bins) with any other star → 53 events; per-event tests on
the original sector light curve (background |σ| < 3, centroid < 4σ, > 0.25 d from a gap, pre/post asymmetry < 3σ)
→ 2 pass; pixel-level difference-image test → **0 single-event candidates**.

**Candidate selection** (`candidates.py`): SDE ≥ 10, SNR ≥ 9, ≥ 3 transits with data, not a harmonic of an earlier
peak, not in a "crowded" period bin (log P bins of 0.004 dex with ≥ max(4, 99.5th percentile) SDE ≥ 10 peaks across
all stars: P ≈ 0.565, 0.592, 2.27 d), not within 1% of 0.5 or 1 d, not 13.7 ± 0.4 or 27.4 ± 0.8 d, Rp < 30 R⊕.

**Automated vetting** (`vet.py`, same detrended 10-min data; depth = weighted mean of −flux within |phase| < 0.4 T14):
odd/even depth difference < 3σ; depth at phase 0.5 < 3σ (one-sided); in-transit flux-weighted centroid shift < 4σ
(per-sector median-filter detrended, window max(0.5 d, 6 T14)); strongest single transit < 40% of total SNR²;
folded SNR > 8; T14/T_c < 1.8; ≤ 2 peaks with SDE ≥ 12 on the star.
**Known signals**: SPOC 2-min TCEs (all MAST TCE files) and the TESS-SPOC FFI DV target list (S36–S86).
**Visual inspection** of the diagnostic plots of all signals passing the automated tests and not matching a TCE
(a manual step; reasons recorded below).

### Vetting funnel (`scripts/search/funnel.py`, `known21.py`, `known62.py`; `out/search/funnel.txt`)

| Stage | N |
|---|---|
| Stars searched | 1,673 |
| BLS peaks recorded | 1,841 |
| Peaks with SDE ≥ 10 | 147 (99 stars) |
| + BLS SNR ≥ 9 | 96 |
| + ≥ 3 transits | 96 |
| + not a harmonic of an earlier peak | 73 |
| + not in a crowded period bin | 64 |
| + not near 0.5/1 d, 13.7/27.4 d | 62 |
| + Rp < 30 R⊕ → pre-selected signals | **62** (60 stars; reproduces `cands.csv` exactly) |
| Failed ≥ 1 automated test | 41 (secondary 22, centroid 24, odd/even 2, single-transit dominated 3, SNR ≤ 8: 3, > 2 strong peaks 3; overlapping) |
| Passed all automated tests | **21** |
| … of which period matches a SPOC 2-min TCE (strict rule) | 11 |
| … rejected on visual inspection: broad quasi-sinusoidal phase curve (stellar variability), not box-shaped (TIC 287438823, 462615036, 140945145, 32089522, 349192028, 278725797, 349273278) | 7 |
| **Retained as candidates** (no TCE/TOI/CTOI at that period) | **3**: TIC 375035131, 199547573, 382098683 |

Sequential counts for the automated tests (in the order odd/even → secondary → centroid → single-transit → SNR →
duration → strong peaks): 62 → 60 → 38 → 27 → 24 → 21 → 21 → 21.
Among all 62 pre-selected signals, 29 match a SPOC 2-min TCE period (strict rule; 11 passed, 18 failed vetting);
49 of the 60 stars have at least one 2-min TCE; 33 are in the TESS-SPOC FFI DV list; none is a TOI or CTOI on
2026-12-10. The 7 visually rejected signals had been flagged by the earlier session; I re-inspected the diagnostic
plots (copied to `catalogs/old_session/cand_full_png/`) and agree (phase curves are broad sinusoid-like dips spanning ≫ T14; TIC 349273278
shows three humps per period and strongly varying per-year depth).

**Short Methods paragraph (draft for the paper):**
> We selected from the TESS-SPOC FFI target lists of Sectors 1–86 all stars observed in at least 30 sectors that
> were not known planet hosts (TOI, CTOI or NASA Exoplanet Archive host as of 2026 December 9) and had TIC v8
> R* < 0.7 R☉, T < 13.5 mag and a contamination ratio < 0.15, giving 1,673 stars (90% with TIC Teff < 4500 K).
> For each star we used the TESS-SPOC PDCSAP light curves of all available sectors (27–43 per star; quality flag 0),
> averaged to 10 min, detrended each sector with a biweight filter (window 0.5–0.72 d, set to three times the
> transit duration of a 60-d orbit) and removed rotational modulation with periods < 2 d by iterative sinusoid
> pre-whitening. We ran a box least-squares search on 30-min bins over 0.5–40 d, with the period grid and box
> durations scaled to the expected transit duration of each star, ranked peaks by signal detection efficiency (SDE)
> relative to the running median and scatter of the SNR spectrum, and iterated up to three times after masking
> detected transits. Signals with SDE ≥ 10, SNR ≥ 9 and ≥ 3 transits that were not period aliases common to many
> stars (62 signals) were vetted automatically (odd/even depths, secondary eclipse, centroid shift, single-event
> dominance, duration vs. stellar density), cross-matched with SPOC TCEs, and inspected by eye. Three signals on three
> stars survived. A separate single-transit search yielded no credible event.
> On TOI-700 the same pipeline recovers planets c, b and d blindly in the first three iterations (Section X).

## 2. Validation on TOI-700 (TIC 150428135) — `scripts/search/toi700.py`, `out/search/toi700.json/.log`

Input: `data/lc_ffi/TOI700_150428135.npz` (29 TESS-SPOC FFI sectors, S1–S69), TIC v8 R* = 0.4195, M* = 0.4133
(MAST; TOI-700 is a known host so it is not in `tic_sel.csv`). Window 0.50 d, 204,661 trial periods, 70 s.
Literature periods: Gilbert et al. 2023 (and Gilbert et al. 2020, Rodriguez et al. 2020), from the NASA Exoplanet
Archive `ps` table (`toi700_nea_ps.csv`).

| Planet | P (Gilbert+2023) [d] | Blind `run()` | P found [d] | ΔP [d] | SDE | SNR | BLS depth [ppm] | transits |
|---|---|---|---|---|---|---|---|---|
| c | 16.051137 | iteration 0 | 16.050915 | −0.00022 | 68.4 | 38.1 | 2217 | 34 |
| b | 9.977219 | iteration 1 | 9.977044 | −0.00018 | 23.9 | 11.8 | 381 | 63 |
| d | 37.42396 | iteration 2 | 37.424915 | +0.00095 | 22.0 | 11.0 | 539 | 19 |
| e | 27.80978 | **not recovered** (the search stops after 3 iterations) | — | — | — | — | — | — |

- b, c, d: recovered blindly, each as the top peak of its iteration, all above the candidate thresholds
  (SDE ≥ 10, SNR ≥ 9). They pass all per-signal vetting tests (odd/even ≤ 0.8σ, no secondary, centroid ≤ 1.5σ,
  SNR 10.5–37), **but all three would fail the "≤ 2 strong peaks per star" rule** (`toi700_vet.log`).
- e (diagnostic only, not part of the blind pipeline): continuing to a 4th iteration, the top peak is
  P = 27.81072 d (SDE 10.05, SNR 6.57, 257 ppm) = TOI-700 e, but SNR 6.6 is below the SNR ≥ 9 cut, so it would not
  have become a candidate. Next iterations give no planet.
- BLS durations are coarse (0.86, 1.46, 2.28 h for c, b, d vs. 1.4, 2.2, 3.3 h in the literature) because of the
  4-value duration grid; this does not affect detection.

## 3. The two weaker signals

Common method (`scripts/search/weak.py`, outputs `out/search/weak/weak_<tic>_<dataset>.json/.png`):
per sector flux/median; wotan biweight 0.5 d, break tolerance 0.4 d; symmetric 5-MAD clip; weights 1/MAD².
Depth = weighted mean of −flux within |phase| < 0.4 T14. Two detrendings: **U** (no mask; null = same light curve at
532 phase offsets in [0.06, 0.94], |offset − 0.5| > 0.05) and **M** (|phase| < 0.75 T14 masked from the trend fit,
trend interpolated; **the null re-detrends with the mask moved to each of 134 null phases**, so signal and null are
treated identically — measuring the null on the light curve masked only at the true phase would inflate the
significance). σ_emp = depth / std(null); p_emp = (n_null ≥ depth + 1)/(n_null + 1) (floor 1/135 for M).
Sub-sample errors (odd/even, per year) = white error × (std null / white error) of variant M. QLP: `KSPSAP_FLUX`
(S ≤ 55) or `DET_FLUX` (S ≥ 56), QUALITY == 0, files cached in `out/search/weak/qlp_<tic>/`.
Split test (`split.py`, `subset.py`): blind `search.run()` on the FFI data of the first part of the baseline only,
ephemeris refined on those data only, then depth + re-detrended null (266 phases) in the held-out sectors.

### 3a. TIC 199547573 (P = 2.643437 d, T0 = 2393.2467 BTJD, T14 = 1.4 h assumed)

Star (TIC v8 / Gaia DR3 1642082309271554688, `stars_nb.log`): Tmag 13.083, Teff 3691 ± 157 K (early M, ~M1),
R* 0.405 ± 0.012, M* 0.397 ± 0.020, G = 14.117, BP−RP = 2.097, ϖ = 11.240 ± 0.013 mas (89.0 pc), RUWE 1.090,
ipd_frac_multi_peak 0, non_single_star 0, RV −6.5 ± 1.7 km/s, TIC contamination ratio 0.006. Expected T_c(circular,
central) = 1.39 h, consistent with the 1.4 h observed.
Search: BLS P = 2.643444 d, SDE 18.3, SNR 10.3, 629 ppm, 295 transits with data; passed all automated tests.

| Data set | Sectors | Depth (M) [ppm] | σ_emp (M) | Depth (U) | σ_emp (U) | null/white |
|---|---|---|---|---|---|---|
| TESS-SPOC FFI (search data) | 36 (S14–85) | 747 ± 68 | 11.0 | 680 ± 62 | 11.0 | 1.01 |
| SPOC 2-min PDCSAP | 24 (S14–18, 20–26, 40, 41, 47, 48, 50–55, 84, 85) | 701 ± 78 | 9.0 | 625 ± 69 | 9.0 | 0.96 |
| QLP (KSPSAP/DET) | 36 (S14–25, 40, 41, 47, 48, 50–58, 60, 74, 75, 77, 79–85) | 765 ± 103 | 7.4 | 695 ± 92 | 7.5 | 1.24 |

p_emp at the floor in every case (no null phase reached the observed depth; 0/134 for M, 0/532 for U).
Consistency (2-min / FFI / QLP, variant M): odd − even = 66 ± 156 / 104 ± 136 / −199 ± 206 ppm (0.4 / 0.8 / 1.0σ);
phase-0.5 depth 120 ± 68 / 76 ± 62 / −72 ± 93 ppm (1.8 / 1.2 / −0.8σ);
per TESS year, FFI: S14–26 845 ± 115, S40–55 561 ± 128, S56–69 706 ± 200, S70–83 754 ± 155, S84–85 1132 ± 284
(χ² = 4.7 / 4 dof); 2-min: 667 ± 110, 667 ± 120, 1101 ± 278 (χ² 2.2 / 2); QLP: χ² 0.7 / 4.
**Out-of-sample:** none possible. All 2-min sectors are a subset of the FFI sectors searched; TESSCut lists no
observation of this star after S85 (query 2026-12-10). The only data not used by the search is QLP S19 (no TESS-SPOC
FFI light curve): 885 ± 640 ppm, 1.4σ_emp, 6 transits — uninformative.
**Split test (pseudo out-of-sample):** blind search on FFI S14–55 only → top peak P = 2.643404 d (SDE 11.1,
SNR 7.5); refined on the same data P = 2.643429 (SNR-1 range 2.643389–2.643490), T0 = 1684.8046. At this
ephemeris the held-out S56–85: FFI 630 ± 126 ppm (5.0σ_emp, p = 0.004, 113 transits); QLP 824 ± 159 ppm (5.2σ_emp, p = 0.004, 119 transits);
2-min S84–85 865 ± 291 ppm (3.0σ_emp, 15 transits). Caveat: the held-out data were part of the full search that selected this star, so this
test is not free of selection bias; it shows that the signal is present in both halves at a common ephemeris.
Pixels: stacked sky-frame difference image (earlier session, `$R/logs/sky199.txt`, `sky_199.png`, 36 sectors):
peak SNR 3.9 at 7″ from the target, SNR 3.2 in the target bin, 178 ppm in the target bin — consistent with the
target but low S/N; cannot exclude the neighbours below.
Neighbours (Gaia DR3 within 60″; all are bright enough to produce 650 ppm if eclipsed, ΔG ≤ 7.97):
G = 19.17 (22.4″, PA 129°), 20.59 (26.0″), 19.29 (34.5″), 18.43 (34.9″), 16.13 (43.6″, PA 260°), 16.49 (45.6″, PA 259°),
19.95 (57.1″), 15.37 (57.5″, PA 274°, RUWE 1.59). Their parallaxes (0.4–2.3 mas) put them in the background.
Prior knowledge: no SPOC 2-min TCE at all for this star (24 2-min sectors, all multi-sector runs to s0014–s0086), not
in the TESS-SPOC FFI DV list, not a TOI/CTOI, no TCE on TIC neighbours within 150″.
Rp ≈ √depth × R* = 1.17 ± 0.08 R⊕ for 700 ± 80 ppm (no limb-darkening correction; a correction lowers it by
~5–8%).

### 3b. TIC 382098683 (P = 4.351693 d, T0 = 2251.6987 BTJD, T14 = 2.1 h assumed)

Star (TIC v8 / Gaia DR3 4762639241115869568): Tmag 11.979, Teff 4454 ± 126 K (≈ K5V), R* 0.623 ± 0.051,
M* 0.70 ± 0.09, G = 12.678, BP−RP = 1.411, ϖ = 7.814 ± 0.014 mas (128.0 pc), **RUWE 1.283** (mildly elevated),
ipd_frac_multi_peak 0, non_single_star 0, RV −6.7 ± 0.9 km/s, contamination ratio 0.006. T_c = 2.08 h.
Search: BLS P = 4.351676 d, SDE 18.4, SNR 10.1, 369 ppm, 151 transits; passed all automated tests. No 2-min data.

| Data set | Sectors | Depth (M) [ppm] | σ_emp (M) | Depth (U) | σ_emp (U) | null/white |
|---|---|---|---|---|---|---|
| TESS-SPOC FFI (search data) | 32 (S1–13, 27, 29–37, 39, 61–64, 66–69) | 405 ± 38 | 10.6 | 347 ± 32 | 10.8 | 1.17 |
| QLP, all | 41 (S1, 2, 4–13, 27, 29–37, 39, 61–64, 66–69, 87–90, 93–98) | 327 ± 43 | 7.7 | 286 ± 36 | 7.9 | 1.37 |
| QLP, S ≤ 69 | 31 | 355 ± 53 | — | — | — | — |
| **QLP S87–98 (never used in the search)**, S1–69 FFI ephemeris | 10 (60 transits) | **274 ± 71** | **3.8** (0/134 null ≥ obs.); 4.0 with 266 re-detrended nulls (274 ± 69, 0/266, p = 0.004; `split/subset_382098683_qlp_S87-98_fullFFIephem.json`) | — | — | — |

Consistency: odd − even −10 ± 76 ppm (FFI, 0.1σ), 43 ± 86 (QLP, 0.5σ); phase 0.5: −15 ± 32 (FFI), −16 ± 36 ppm (QLP);
per year FFI 357 ± 64 / 425 ± 63 / 442 ± 74 (χ² 0.9 / 2); QLP 261 ± 89 / 324 ± 87 / 504 ± 97 / 360 ± 92 (S87–96) /
119 ± 123 (S97–98) (χ² 6.9 / 4, p ≈ 0.14).
Ephemeris propagation to S87–98: σ_P × 290–360 epochs ≈ 0.026–0.032 d (0.6–0.8 h) vs. the ±0.84 h in-transit window,
so the out-of-sample depth may be diluted by timing error.
**Split test:** blind search on FFI S1–39 only → top peak P = 4.351609 (SDE 14.4, SNR 8.4); refined P = 4.351598
(range 4.351543–4.351631), T0 = 1329.1534. Held-out at this ephemeris: FFI S61–69 357 ± 87 ppm (4.1σ_emp, p = 0.004,
40 transits); QLP S61–69 410 ± 114 ppm (3.6σ_emp, 45 transits); QLP S87–98 125 ± 68 ppm (1.8σ_emp, p = 0.026, 60 transits).
The S1–39 ephemeris is too imprecise for S87–98: its predicted mid-times there differ by ≈ 0.9 h from the S1–69
ephemeris (≈ 0.6 h at S61–69), comparable to the ±0.84 h in-transit window, so the depth is diluted. The
proper prediction test is the one in the table above (ephemeris from all search data S1–69, tested on S87–98).
Pixels (`$R/logs/sky382.txt`, `sky_382.png`, 32 sectors): the dimming map peaks on the target (target-bin SNR 5.1,
153 ppm), but the highest-SNR pixel (SNR 7.2) is 67″ to the N–NW (ΔRA −15″, ΔDec +65″), with roughly 1/3 of the
target-bin dimming. The nearest Gaia source to that spot is G = 20.11 (14″ from it, 77.7″ from the target); nothing
brighter than G ≈ 18.9 within 50″ of it. Unexplained; a source that far cannot produce the dimming on the target
through the TESS PSF wings, but a second variable at the same period (or a systematic) cannot be excluded.
Neighbours within 40″ (all ΔG ≤ 8.6, so able to host a 360-ppm eclipse): G = 20.32 (24.9″), 18.84 (27.0″, BP−RP 2.36),
18.00 (37.7″); bright ones further out: G = 13.95 (82.5″, RUWE 1.77), 14.99 (79.0″).
Prior knowledge: not observed at 2-min cadence (no 2-min TCE); **the TIC is in the TESS-SPOC FFI DV list**: one
single-sector S39 TCE at P = 15.0417 d (DV fit 15.0512 ± 0.0088 d, T0 = 2364.4255 BTJD, 3007 ppm, 5.5 h, MES 8.07,
2 transits; `catalogs/old_session/dvr382.xml`) — not related (P ratio 3.457; epoch 0.10 in phase from a predicted transit;
depth 8× larger). Not a TOI/CTOI; no TCE on neighbours.
Rp ≈ 1.27 ± 0.13 R⊕ for 350 ± 40 ppm (no LD correction).

### 3c. Recommendation

| TIC | P [d] | T0 [BTJD] | Depth [ppm] | T14 [h] | Rp [R⊕] | Detections (σ_emp, red-noise calibrated) | Caveats |
|---|---|---|---|---|---|---|---|
| 199547573 | 2.643437 ± 0.000054 | 2393.2467 | 700 ± 80 (2-min) | 1.4 ± 0.2 | 1.17 ± 0.08 | FFI 11.0, SPOC 2-min 9.0, QLP 7.4; split test (ephemeris from S14–55, tested on S56–85): FFI 5.0, QLP 5.2 | all data share the same photons; no out-of-sample data exist; difference image low S/N (3.2σ at target); 8 Gaia neighbours within 60″ able to mimic the depth |
| 382098683 | 4.351693 ± 0.00009 | 2251.6987 | 350 ± 40 | 2.1 ± 0.3 | 1.27 ± 0.13 | FFI 10.6, QLP 7.7; **out-of-sample QLP S87–98: 3.8–4.0** (S1–39-only ephemeris: 1.8, timing-diluted) | out-of-sample < 5σ; RUWE 1.28; no 2-min data; unexplained SNR-7 difference-image feature 67″ N–NW; shallow (350 ppm) on a K5 star |

(P uncertainties and T14 are from the earlier session (`VYSLEDKY.md`, `logs/ref382.txt`); not re-derived here.)

- **TIC 199547573 — include in a clearly labelled lower-confidence table ("signals of interest, not vetted at the
  pixel level / no independent photons")**, not as a candidate on par with TIC 375035131. Reasons for: three
  pipelines (different apertures, cadences, detrending) give consistent depths at 7–11σ_emp; odd/even, secondary,
  per-year depths and duration all consistent with a small planet on the TIC star; a blind search of the first
  half of the data alone finds it as the top peak, and its ephemeris predicts the transit in the second half
  (FFI 5.0σ, QLP 5.2σ). Reasons for caution: no TESS data
  outside the searched epochs exist (TESSCut: last sector S85), so no clean prediction test on new photons is
  possible, and the split test is not free of selection bias; the 2-min and QLP detections share photons
  with the search data; the difference image is weak; SPOC TPS never produced a TCE for it (reason unknown).
- **TIC 382098683 — omit from the main text, or list in the same lower-confidence table with explicit flags.** It is
  the only one of the two with a genuine out-of-sample test, and that test is positive (274 ± 71 ppm, consistent
  with the in-sample 355 ± 53 ppm; no null phase out of 266 reached it) but only 3.8–4.0σ, below the ~5σ bar,
  and it drops to 1.8σ if the ephemeris is taken from S1–39 only (timing dilution, see 3b). Together with the off-target
  difference-image feature and RUWE 1.28, I would not call it a candidate. Conservative choice: omit, or one table
  row with "flag: out-of-sample 3.8–4.0σ; off-target difference-image feature".

## 4. Prior-knowledge re-check (2026-12-10)

| Check | Source / URL | Date | Result for 375035131 / 199547573 / 382098683 |
|---|---|---|---|
| ExoFOP TOI table | https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv → `catalogs/exofop_toi_2026-12-10.csv` (8,183 rows, max TOI 7942.01, last alert 2026-12-04, last update 2026-12-09) | 2026-12-10 08:27 UTC | not present / not present / not present. Nearest TOI on the sky: 33′ (TOI-1222), 33′ (TOI-5601), 13′ (TOI-199) |
| ExoFOP CTOI table | https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv → `catalogs/exofop_ctoi_2026-12-10.csv` (5,139 rows) | 2026-12-10 | not present (×3). Nearest CTOI 66′ / 31′ / 106′ |
| SPOC 2-min TCEs | all `*_dvr-tcestats.csv` on https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html (s0001–s0109 single-sector + all multi-sector runs up to s0001–s0096, s0014–s0086); our table `data/tce2min.csv.gz` has exactly this file list (page saved as `catalogs/mast_tce_bulk_page.html`) | 2026-12-10 | 375035131: 25 TCEs, none at P, P/k or kP (k ≤ 5) or 3/2, 2/3 within 1% (they are rotation harmonics 0.464/0.928/1.856 d and single-event/long-period artefacts); notably no TCE in the s0001–s0092/s0001–s0096 runs. 199547573: no TCE at all. 382098683: no 2-min data. No TCE on any TIC within 150″ of any of the three (`tce_check.txt`) |
| TESS-SPOC FFI TCEs | DV download scripts https://archive.stsci.edu/hlsps/tess-spoc/download_scripts/ (S36–S86 + S56–S69; no newer DV scripts) → TIC list (115,201 TICs) copied to `catalogs/old_session/spoc_ffi_tce_tics.txt` | 2026-12-10 (index re-fetched) | 375035131: no; 199547573: no; 382098683: yes, S39 TCE at 15.04 d — unrelated (see 3b). No FFI DV before S36 exists |
| NASA Exoplanet Archive | used only for the host exclusion (2026-12-09) and TOI-700 periods | — | — |

## 5. Figures

- `paper/figures/weak_candidates_fold.pdf` (PNG copy `out/search/weak/weak_candidates_fold.png`) — *Phase-folded
  light curves of the two lower-confidence signals. Top: TIC 199547573 in TESS-SPOC FFI (search data), SPOC 2-min and
  QLP; bottom: TIC 382098683 in TESS-SPOC FFI (search data), QLP S1–69 and QLP S87–98 (data never used in the search).
  Points: 20-min bins (transit-masked biweight detrending); error bars include the empirical red-noise factor;
  dashed line: mean in-transit depth; grey band: ±T14/2.* (script `scripts/search/fig_weak.py`)
- Diagnostic only (not for the paper): `out/search/weak/weak_<tic>_<ds>.png` (fold + null histogram).

## 6. Scripts and outputs

`funnel.py` → `funnel.txt`, `funnel_cands_with_flags.csv`, `all_bls_peaks.csv`; `known21.py` → `pass21_crossmatch.csv`;
`known62.py`; `toi700.py` → `toi700.json/.log`; `toi700_vet.py` → `toi700_vet.json/.log`; `stars_nb.py` →
`stars_nb.json/.log`, `gaia_nb_<tic>.csv`, `tic_nb_<tic>.csv`; `tce_check.py` → `tce_check.txt`;
`weak.py` + `run_weak.sh` → `weak/`; `split.py`, `subset.py` → `split/`, `split.log`, `split_*_heldout.log`;
`fig_weak.py`; catalogs in `catalogs/` (old-session files that live in the volatile `$O` scratch area — selection scripts, single-event tables, FFI-DV TIC list, DV XML, the 39,507-star n ≥ 30 list with known-host flags, diagnostic PNGs — copied to `catalogs/old_session/`); `tic_params.csv` (TIC v8 for the 4 stars); `data_volume.txt`.

## 7. Literature (ids verified via ADS by the refs agent, `out/refs/ads_hits.json`)

- Ricker et al. 2015, JATIS 1, 014003 (2015JATIS...1a4003R) — TESS
- Jenkins et al. 2016, SPIE 9913, 99133E (2016SPIE.9913E..3EJ) — SPOC
- Caldwell et al. 2020, RNAAS 4, 201 (2020RNAAS...4..201C) — TESS-SPOC FFI light curves
- Huang et al. 2020a,b, RNAAS 4, 204 and 206; Kunimoto et al. 2021, RNAAS 5, 234 — QLP
- Twicken et al. 2018, PASP 130, 064502; Li et al. 2019, PASP 131, 024506 — DV / TCEs
- Smith et al. 2012, PASP 124, 1000; Stumpe et al. 2012, PASP 124, 985; 2014, PASP 126, 100 — PDC
- Stassun et al. 2019, AJ 158, 138 — TIC v8
- Guerrero et al. 2021, ApJS 254, 39 — TOI catalogue
- Kovács, Zucker & Mazeh 2002, A&A 391, 369 — BLS
- Lomb 1976, Ap&SS 39, 447; Scargle 1982, ApJ 263, 835 — periodogram
- Hippke et al. 2019, AJ 158, 143 — wotan
- Gaia Collaboration, Vallenari et al. 2023, A&A 674, A1 — Gaia DR3
- Gilbert et al. 2020, AJ 160, 116; Rodriguez et al. 2020, AJ 160, 117; Gilbert et al. 2023, ApJL 944, L35 — TOI-700
- Software: numpy (Harris et al. 2020, Nature 585, 357), astropy (2013, 2018, 2022), numba, lightkurve (no ADS hit
  found by the refs agent).
