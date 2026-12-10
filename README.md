# TIC 375035131: A 3.96-Day Transiting Planet Candidate Around a Young M4 Dwarf

Analysis code, derived data products, posterior samples, and manuscript sources accompanying:

> **A 3.96-Day Transiting Planet Candidate Around the Apparently Young M4 Dwarf TIC 375035131**  
> Branislav Mateáš (Masaryk University, Brno, Czech Republic)

**Note:** TIC 375035131 b is reported strictly as a **planet candidate**, not a confirmed or statistically validated planet. High-resolution imaging, optical spectroscopy, and ground-based multi-band transit photometry are required to confirm its planetary nature and host age.

## Repository Structure

- `paper/` — LaTeX manuscript (`main.tex`), NASA ADS BibTeX bibliography (`refs.bib`), compilation script (`build.sh`), and publication figures (`figures/*.pdf`).
- `scripts/` — Full Python analysis pipeline:
  - `scripts/search/` — TESS-SPOC FFI BLS search, vetting funnel, TOI-700 blind validation, and weaker signals (`TIC 199547573`, `TIC 382098683`).
  - `scripts/star/` — Gaia DR3 CMD, stellar luminosity/radius/mass/density (BHAC15), BANYAN $\Sigma$ kinematics & local calibration, SPOC 2-min rotation and flare rates.
  - `scripts/fit/` — Light-curve detrending (`pw_bw03`, `pw_bw05`, `bw05`, GP), collision-free empirical-null detection significance, FFI-only ephemeris, Sectors 87–98 out-of-sample tests, `batman` + `emcee` transit modeling, grazing degeneracy check, and injection–recovery.
  - `scripts/oos/` — Blind random-ephemeris out-of-sample test (20,000 trials over $P' \in [3, 5]$\,d).
  - `scripts/qlp/` — QLP 39-sector independent reduction and Sectors 87–98 out-of-sample check.
  - `scripts/pix/` — Sky-frame in-transit centroid shifts with `TESS_PRF` scene modeling, stacked 32-sector FFI difference images, and `TRICERATOPS` false-positive probability runs (TIC and young-star sensitivity tests).
  - `scripts/weakeph/` — Ephemeris refinement for the two weaker signals.
- `data/` — Derived data products (all raw TESS and Gaia data are public at MAST and the Gaia Archive):
  - `data/fit/lc_2min_pw_bw03_ffionly.npz`, `data/fit/lc_ffi_pw_bw03_ffionly.npz` — Primary detrended SPOC 2-min (41 sectors) and TESS-SPOC FFI (32 sectors) light curves.
  - `data/fit/post_2min_pw_bw03_all_null_ng.npz` — Converged MCMC posterior samples conditional on non-grazing geometry ($b < 1 - k$).
  - `data/fit/fit_*.json`, `signif_*_v2.json`, `oos_pw_bw03_*.json`, `injrec_summary.json` — Fitted parameters, empirical-null statistics, out-of-sample tests, and injection–recovery results.
  - `data/pix/` — Per-sector centroid shifts, neighbour hypothesis tests, sensitivity grid, difference-image summary, and TRICERATOPS runs.
  - `data/star/` — Per-sector rotation periods/amplitudes, flare catalogue, BANYAN $\Sigma$ calibration and RV grid, TESS GI programme list.
  - `data/search/`, `data/qlp/`, `data/oos/`, `data/weakeph/` — Vetting funnel, TOI-700 recovery, QLP and blind OOS logs, weaker-signal ephemerides.

## Key Ephemeris (Non-Grazing Conditional Fit)

- $P = 3.9620626^{+0.0000097}_{-0.0000091}$\,d
- $T_0 = 2459560.94480^{+0.00232}_{-0.00212}$\,BJD$_{\rm TDB}$
- $T_{14} = 2.32^{+0.17}_{-0.13}$\,h, $k = R_p/R_\star = 0.0335^{+0.0025}_{-0.0021}$ ($R_p = 1.79^{+0.23}_{-0.21}\,R_\oplus$ for $R_\star = 0.49 \pm 0.05\,R_\odot$)

## Software Requirements

Python 3.12 with `numpy`, `scipy`, `pandas`, `matplotlib`, `astropy`, `astroquery`, `lightkurve`, `wotan`, `numba`, `batman-package`, `emcee`, `corner`, `celerite2`, `banyan_sigma`, `tess-prf`, and `triceratops`. Scripts record local workspace paths from the original analysis environment; update the path constants at the top of each script before re-running.

## AI Use Disclosure

The data analysis, code, and initial manuscript drafting were carried out with Claude (Anthropic), with manuscript completion and independent review assistance from Gemini (Google) and Codex/GPT (OpenAI), directed and verified by the author.

## License

Code is released under the MIT License; derived data tables and figures under CC-BY-4.0.
