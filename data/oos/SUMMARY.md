# Out-of-sample random-ephemeris test (lead author's own check; revised after the Gemini interim review)

Script: `analysis/scripts/oos/oos_random_ephem.py`. Data: SPOC 2-min PDCSAP of TIC 375035131, Sectors 87, 89, 90, 93-98
only (never used in the search). Detrending is blind (no transit mask), so the signal and every null trial are treated
identically (this suppresses part of the transit depth: 682 ppm here vs ~1040 ppm with transit-masked detrending).
Ephemeris tested: FFI-only (S1-69) MCMC ephemeris of agent A: P = 3.9620350 d, T0 = 2160.77567 BTJD; box |phase| < 0.4*T14, T14 = 2.27 h.
Null: 20,000 random ephemerides, P' uniform in 3-5 d (close to P so the number of in-box points, hence the null variance,
is comparable; v1 used 1-10 d, which mixed variances - fixed), random epoch, excluding P' within 2% of P, 0.8P, 1.25P and
of integer/half-integer multiples of P_rot = 0.928 d. Trials overlap partly in time, so they are not strictly independent.

| Detrending (blind) | depth [ppm] | white err | null mean / std [ppm] | null >= obs (depth) | null >= obs (SNR) | p_emp | (d-mean)/std |
|---|---|---|---|---|---|---|---|
| prewhitening + biweight 0.3 d (lower noise) | 682 | 152 | -83 / 193 | 0 / 20000 | 0 / 20000 | < 5e-5 | 4.0 |
| biweight 0.5 d only (rotation residuals remain) | 785 | 162 | -83 / 297 | 57 / 20000 | 48 / 20000 | 0.003 | 2.9 |

v1 (P' 1-10 d) results, superseded: 10/20000 (pw_bw03), 375/20000 (bw05).

QLP S87-98 with the FFI-only ephemeris (re-detrended null, 266 phases, ~41 independent windows; `analysis/out/qlp/qlp375_null_ffieph.log`):
1212 +- 204 ppm white, null std 318 ppm -> 3.8 sigma_emp (no mean subtraction) / 4.1 (mean-subtracted); no null window deeper (floor p ~ 1/42).
(Earlier QLP run used the all-data ephemeris for S87-98 - data leakage, superseded.)
