# Fixed-timing recurrence in Sectors 87–98

[The script](../../scripts/oos/oos_random_ephem.py) uses 164,235 retained SPOC two-minute PDCSAP measurements from Sectors 87, 89, 90 and 93–98. These sectors were excluded from the discovery search. The analysis protocol changed after the later data were inspected. All three checks are retrospective.

The first row uses the [original FFI BLS peak](../search/funnel_cands_with_flags.csv) with P = 3.962088279 d, T0 = 1328.724249 BTJD and duration 2.185980 h. The other rows use P = 3.962035 d and T0 = 2160.77567 BTJD from a fit to Sectors 1–69 FFI fluxes. Its initial mask and the 2.27 h duration used information from all 41 two-minute sectors.

| Timing and unmasked detrending | Depth ± white error (ppm) | Control mean / std (ppm) | Depth ≥ observed | SNR ≥ observed |
|---|---:|---:|---:|---:|
| [Discovery BLS, prewhitening + 0.3 d biweight](oos_random_ephem_pw_bw03_bls.json) | 742 ± 155 | −82 / 197 | 0 / 20,000 | 0 / 20,000 |
| [Fitted FFI, prewhitening + 0.3 d biweight](oos_random_ephem_pw_bw03.json) | 682 ± 152 | −83 / 193 | 0 / 20,000 | 0 / 20,000 |
| [Fitted FFI, 0.5 d biweight alone](oos_random_ephem_bw05.json) | 785 ± 162 | −80 / 297 | 57 / 20,000 | 48 / 20,000 |

Each run detrends once without transit masks, then evaluates the target and controls on the same residuals in boxes of width 0.8 times the specified duration. The random periods are uniform over 3–5 d with uniform phase (seed 42), excluding periods within 2% of P, 0.8P, 1.25P and integer or half-integer multiples of 0.928 d. Control windows can overlap. The JSON rank fractions use (count + 1) / 20,001. They describe this restricted comparison on the observed data and give no survey-wide false-alarm probability or probability of planetary origin.

The [QLP reduction](../qlp/qlp375_null_ffieph.log) uses the fitted timing and shares photons with SPOC. Its later-sector depth is 1212 ± 204 ppm (white error), with a null standard deviation of 318 ppm and a mean-subtracted standardized depth of 4.1.

## Second BLS peak at 1.261 d

The discovery search returned [two more peaks](../search/tic375035131_peaks.json) after the 3.96-d transits were masked: 1.261172 d (SDE 9.27, SNR 7.70) and 14.734808 d (SDE 8.86, SNR 7.59). Both are below the survey thresholds (SDE ≥ 10, SNR ≥ 9). [This script](../../scripts/oos/second_peak.py) measures them at their original BLS period, epoch and duration in the same nine sectors. The detrending masks no transit, and cadences within 0.07 d of the 3.96-d transits predicted by the all-sector two-minute fit (Table 4) are then dropped. The discovery-timing test of the primary above does not use this veto. [Full results](second_peak.json).

| Detrending | 1.261 d: depth ± white error (ppm) | Control mean / std (ppm) | Depth ≥ observed | 14.735 d: depth ± white error (ppm) | Depth ≥ observed |
|---|---:|---:|---:|---:|---:|
| Prewhitening + 0.3 d biweight | 345 ± 106 | −97 / 139 | 14 / 20,000 | 32 ± 261 | 7,414 / 20,000 |
| Prewhitening + 0.5 d biweight | 358 ± 106 | −105 / 152 | 28 / 20,000 | 158 ± 262 | 5,343 / 20,000 |
| 0.5 d biweight alone | 536 ± 113 | −99 / 190 | 25 / 20,000 | −417 ± 277 | 14,525 / 20,000 |

The 1.261-d dip recurs and the 14.7-d dip does not. The check is retrospective. The [centroid and matched-sector tests](../secondary/README.md) favour a source near the target but show reduction-dependent depths. We leave its origin open. Without its windows, the 3.96-d depth at the discovery BLS timing is 679 ± 160 ppm instead of 742 ± 155 ppm.
