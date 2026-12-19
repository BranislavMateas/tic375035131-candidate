# Independent analysis of the 3.962-day dip

A second analysis of the SPOC two-minute light curves, written to test whether the result depends on the main pipeline. It shares no code with it and uses no `wotan`, `batman` or `emcee`. It was written without access to the paper or the archived fits until the results were saved, but it was not fully blind. Its brief gave the approximate period (3.96 d) and depth (0.1%), the rotation period (0.928 d), the adopted stellar radius, the limb-darkening priors, the sectors used in the search, the filters of the main pipeline and the models to compare. A rules file said that a binary at 7.924 d remains possible, that the tests on Sectors 87–98 are retrospective and that the empirical noise is up to about twice the white noise. Section 4.4 of the paper summarizes it.

| File | Contents |
|---|---|
| [PLAN.md](PLAN.md) | Method fixed before the transit depth was measured, and the one extension made after the first fit |
| [results.json](results.json) | Fits, model comparison, starspot tests, seasons and controls |
| [later.json](later.json) | Depth in all sectors and in Sectors 87–98 at four ephemerides. Written **after** comparison with the paper |
| [wide.json](wide.json) | Starspot, parity and phase tests and the folded curve at the final timing (doubled range). Also written after the comparison. The paper quotes these |
| [season.json](season.json) | Best time shift of each season at the final timing |
| [windows2027.json](windows2027.json) | Predicted 2027 mid-transit times relative to Table 4, from [this script](../../scripts/independent/windows2027.py) |

## Main results

| Quantity | Value |
|---|---|
| Period, planned timing prior | 3.9620203 +0.0000086/−0.0000165 d. This prior (±6 s) excluded the period in the paper |
| Period, timing range doubled | 3.9620478 +0.0000126/−0.0000239 d |
| Radius ratio, depth (doubled range, non-grazing) | 0.0312 +0.0032/−0.0030, 1058 +177/−176 ppm |
| Improvement in χ² over rotation alone | 50.0 planet, 45.6 grazing planet, 45.8 binary at twice the period |
| ln marginal likelihood, non-grazing planet over binary | −3.6 to +1.0, depending on the priors. The prior rate of such binaries is not included |
| Box depth at the transits and at 1–10 whole rotations away, first run | 899 ± 157 ppm, and at most 1.64σ from zero in 20 shifts (a brightening) |
| The same at the final timing | 910 ± 157 ppm, and at most 1.91σ (a brightening) |
| Depth against rotation phase, two phase conventions | p = 0.38 and 0.80 in the first run, 0.92 and 0.65 at the final timing |
| Best time shift per season, final timing | +30, 0, 0 and 0 minutes for S1–13, S27–39, S62–69 and S87–98. The first improves χ² by only 2.7 over no shift |

Depth in a 90-minute box in Sectors 87–98, with errors from 1,024 controls that keep the period and shift the phase:

| Ephemeris | Depth (ppm) | σ_emp | Controls at least as deep |
|---|---:|---:|---:|
| Original full-frame-image search | 764 ± 268 | 2.9 | 7 |
| Full-frame-image timing fit | 951 ± 247 | 3.8 | 0 |
| All-sector two-minute fit | 800 ± 258 | 3.1 | 2 |
| This code, Sectors 1–69 only | 389 ± 262 | 1.5 | 78 |

With the drifting controls fixed in advance, the last row gives 389 ± 288 ppm. That is 1.35σ from zero, and 1.38σ above the control mean of −8 ppm. The paper quotes 1.4, above the control mean as in the rest of its Table 3. The 288 ppm is the white error times the rms of the control signal-to-noise ratios. The standard deviation of the control depths, used in the other rows, is 284 ppm and gives 1.40. By signal-to-noise ratio, 88 of the 1,024 controls are at least as high. The count of 78 in the paper comes from the phase shifts in the table above. The last ephemeris runs 60 minutes early by BTJD 4000 relative to the all-sector fit. Resampling the events of Sectors 1–69 gives a 95% range of −99 to +4 minutes for this offset.

The original search ephemeris lies 2–6 minutes before the all-sector fit of Table 4 in Sectors 87–98, the fitted full-frame-image timing 16–20 minutes and the last row of the table 48–61 minutes (at the events with data). Table 4 includes these sectors, so this comparison is not independent.

For the observing runs of early 2027 the final fit places mid-transit 8–9 minutes before Table 4, with a 68% range of 22–23 minutes early to 1 minute late.

The best binary at twice the period contributes 1.07% of the light in the final fit (4.9 mag fainter), against 0.33% in the main analysis (6.2 mag). A bright, grazing pair at the lower density limit of the prior (0.1 g/cm³) fits equally well, but that density does not describe a dwarf.

## Checks

- The ring integration agrees with batman to 2.1 ppm for four geometries, two of them grazing.
- A separate reimplementation of the box estimator gives the same depths and errors (to 1 ppm) for all sectors and for Sectors 87–98 at all four ephemerides.
- Recomputed with batman templates, the χ² improvements agree within 2.4 for both timing ranges and all three models.
- An injected transit of 1,377 ppm is recovered at 1,513 +193/−179 ppm, with the duration 15 minutes too long.

## Reproduce

Run in an empty working directory that contains copies of the scripts. The fits take a few minutes on three cores.

```bash
mkdir -p local/independent && cp scripts/independent/* local/independent/ && cd local/independent
bash run.sh ../../local/venv/bin/python "$TIC_RAW/spoc2min"
../../local/venv/bin/python later.py "$TIC_RAW/spoc2min" later.json
../../local/venv/bin/python wide.py "$TIC_RAW/spoc2min" results.json wide.json
../../local/venv/bin/python season.py "$TIC_RAW/spoc2min" results.json season.json
cd ../.. && local/venv/bin/python scripts/independent/fig.py local/fig_independent.pdf
```

The last command draws the figure from the archived `data/independent/wide.json`, not from the new run.
