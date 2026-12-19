# Host star TIC 375035131

These notes describe the stellar analysis. The [scripts](../../scripts/star/) and selected results accompany the [manuscript](../../paper/main.pdf). Historical paths beginning with `out/star/` refer to intermediate products, some of which require the original archive downloads.

## 0. Main findings

1. **The host is already a published member of a young association.** It is listed as an *adopted member of
   Carina-Extended (Car-Ext)* in Luhman (2024, AJ 168, 159; Table 3), as a *new highly likely member of Carina*
   (no RV) in Lee et al. (2022, MNRAS 511, 6179; Table B1; ΣP_kin = 99.9 %, P_kin(Carina) = 91.8 %), and as a member
   of the Theia 113 string in Kounkel & Covey (2019, AJ 158, 122). Luhman (2024) gives a Li-depletion age of
   **33.7 (+2.0/−1.9) Myr for Car-Ext/Columba/χ¹ For**. These earlier associations used no radial velocity for this star.
2. BANYAN Σ result is **strongly model-dependent**: P(field) = 0.02 % with the default (MOCAdb, Gagné et al. 2026)
   models, but **P(field) = 42.5 %** (P(CAR) = 56.8 %) with the original Gagné et al. (2018) models. The earlier
   "99.98 % young" statement reproduces only with the new models and should be quoted together with the 2018 result
   and the calibration in §4.3: only 0.45 % (MOCAdb) / 4.6 % (2018 models) of 2,000 random Gaia stars at the same
   distance and sky region get a field probability as low as the target's.
3. The star is **1.18 ± 0.41 mag above the Pecaut & Mamajek dwarf sequence** in M_G at its BP−RP (1.41 mag above the
   median of a random 100-pc Gaia sample). The earlier "~1.7 mag above the MS" **does not reproduce** (no script in the
   earlier pipeline computed it); use 1.2–1.4 mag.
   The excess over the equal-mass-binary line (0.753 mag) is 0.42–0.66 mag, i.e. ~1.6σ given the MS width.
4. Young-star parameters (single star, BHAC15): L = 0.0233 ± 0.0022 L☉, Teff = 3220 ± 150 K, R = 0.49 ± 0.05 R☉,
   M ≈ 0.18 (+0.10/−0.07) M☉, age ~15–35 Myr depending on method (consistent with Car-Ext's 33.7 Myr);
   ρ★ = 2.2 (+2.2/−1.2) g cm⁻³, versus 7.5 ± 0.8 g cm⁻³ for the TIC main-sequence values.
5. P_rot = 0.9281 ± 0.0012 d (median ± sector-to-sector scatter, 41 sectors 2018–2026), stable; the modulation
   amplitude varies by a factor ~3 (half peak-to-peak 0.4–1.5 %), consistent with Ramsay et al. (2024), who list this
   star among 29 M dwarfs with significantly variable rotational amplitude. ~151 flare candidates in 894 d
   (0.17 d⁻¹ above a ~2.5 % peak-amplitude threshold).
6. TESS 2-min data were requested by **10 GI programmes** in Cycles 1, 3, 5, 7, 8 (list in §6.2); the 2-min data of
   Cycle 5 came from G05105 (PI Davenport) *and* G05106 (PI Gillen) — G05105 is **not** a Gillen programme.

---

## 1. Catalogue data (verified from primary catalogues)

Script: `01_gaia_target.py` (Gaia DR3 via ESA TAP, incl. 2MASS/AllWISE best-neighbour crossmatch),
`03_tic_mast.py` (TIC v8 via MAST). Logs: `01_gaia_target.log`, `03_tic_mast.log`. Raw: `raw/gaia_*.csv`, `raw/tic_*.csv`.

| Quantity | Value | Source |
|---|---|---|
| Gaia DR3 source_id | 5477414712199334016 | Gaia DR3 |
| 2MASS / AllWISE | J06383532−6233382 (sep 0.06″) / J063835.34−623337.8 (0.04″) | Gaia DR3 best-neighbour tables |
| SIMBAD main id / otype | UCAC4 138-008296, Er* (eruptive variable; from Günther et al. 2020) | SIMBAD (CfA mirror) |
| RA, Dec (ICRS, ep. 2016.0) | 99.647286, −62.560481 (±0.02 mas) | Gaia DR3 |
| l, b | 272.336°, −25.319° | Gaia DR3 |
| parallax | 10.9224 ± 0.0188 mas (ϖ/σ = 582) | Gaia DR3 (no zero-point correction; Lindegren+21 ZP ~−0.02 to −0.04 mas changes d by <0.4 %) |
| distance | 91.56 ± 0.16 pc (1/ϖ); Bailer-Jones+21 geometric 91.20 (91.04–91.37) pc | Gaia DR3; via Luhman 2024 table |
| μα*, μδ | 6.796 ± 0.033, 30.436 ± 0.023 mas/yr | Gaia DR3 |
| G, BP, RP | 14.7666, 16.4326, 13.5278 mag (flux S/N 1695, 212, 786) | Gaia DR3 |
| BP − RP | 2.905 ± 0.005 (formal) | Gaia DR3 |
| RUWE | 1.087 | Gaia DR3 |
| astrometric_excess_noise | 0.081 mas (sig 1.85) | Gaia DR3 |
| ipd_frac_multi_peak / ipd_frac_odd_win | 0 / 0 | Gaia DR3 |
| ipd_gof_harmonic_amplitude | 0.025 | Gaia DR3 |
| phot_bp_rp_excess_factor | 1.474; corrected C* = +0.007 (0.5σ of the Riello+21 G-dependent scatter) | Gaia DR3; Riello et al. 2021 eq. 6 |
| non_single_star / duplicated_source | 0 / False | Gaia DR3 |
| radial_velocity | none (no Gaia RV) | Gaia DR3 |
| visibility_periods_used | 24 | Gaia DR3 |
| GSP-Phot Teff, logg, [M/H], A_G | 3492 K, 4.74, +0.28, 0.72 mag (A_G not credible at 92 pc; see §3) | Gaia DR3 AP |
| FLAME R, L | 0.526 R☉, 0.0371 L☉ (both inflated by the spurious A_G) | Gaia DR3 AP |
| MSC teff1 | 3328 K | Gaia DR3 AP |
| 2MASS J, H, Ks | 11.707 ± 0.021, 11.182 ± 0.025, 10.896 ± 0.023 (ph_qual AAA) | 2MASS via Gaia archive |
| AllWISE W1, W2, W3, W4 | 10.772 ± 0.023, 10.584 ± 0.020, 10.413 ± 0.046, >9.42 (U) (cc_flags 0) | AllWISE via Gaia archive |
| IR excess | none in W2/W3 (Luhman 2024: disk type III) | Luhman 2024 |
| X-ray | eRASS1 source 1eRASS J063835.2−623340, 0.064 ± 0.010 ct/s, 2.55″ from Gaia position (pos. err 1.88″) | Luhman 2024 Table 3 (Merloni+24) |
| TIC v8 (ver. 20190415) Tmag | 13.458 ± 0.007 | TIC v8 (MAST) |
| TIC Teff, logg | 3226 ± 157 K, 4.799 ± 0.005 | TIC v8 (cool-dwarf list) |
| TIC R, M | 0.431 ± 0.013 R☉, 0.426 ± 0.020 M☉ (main-sequence relations) | TIC v8 |
| TIC ρ, L | 5.33 ± 0.23 ρ☉ (= 7.51 g cm⁻³), 0.0181 ± 0.0046 L☉ | TIC v8 |
| TIC contratio | 0.0374 (numcont 120) | TIC v8 |

**Close companions.** No Gaia DR3 source within 5″ (nearest: 18.6″, G = 17.17, ϖ = 1.35 mas, i.e. background;
then 19.5″, G = 18.38; 26.4″, G = 20.6; 45.5″, G = 12.73, ϖ = 1.38 mas = TIC 375035137). Full list ≤ 60″:
`raw/gaia_within60.csv`. Together with RUWE 1.09, ipd_frac_multi_peak = 0, low ipd_gof_harmonic_amplitude, and
C* ≈ 0, there is no Gaia evidence for a companion; this does **not** exclude a close (≲0.1″, ≲10 au) or faint companion.

**Co-moving neighbour.** Gaia DR3 5478220654222534016 (46′ away, ≈1.2 pc projected; G = 11.63, BP−RP = 1.52,
ϖ = 10.838 ± 0.011 mas, μ = (9.71, 30.89) mas/yr, Gaia RV = 20.41 ± 0.83 km/s, RUWE 1.02) is also an adopted Car-Ext
member in Luhman (2024; RV listed there 21.8 km/s) and in Theia 113. It is the only Gaia DR3 star within 1° with
|Δϖ| < 1.5 mas and |Δμ| < 5 mas/yr (`raw/gaia_comoving_1deg.csv`).

## 2. Gaia CMD (fig_cmd.pdf)

Scripts: `02_gaia_cmd_bg.py` (background), `07_stellar_params.py` (numbers), `08_fig_cmd.py` (figure).
Background: 24,577 Gaia DR3 stars, ϖ > 10 mas, ϖ/σ > 10, RUWE < 1.4, BP−RP available, `random_index < 1.8e8`
(≈10 % random subset). No extinction correction (d = 92 pc; TIC E(B−V) = 0; assumed A = 0).

- M_G = 9.958 ± 0.004 mag; BP−RP = 2.905.
- Dwarf sequence (Mamajek EEM table v2022.04.16 = updated Pecaut & Mamajek 2013 Table 5) at BP−RP = 2.905:
  M_G(MS) = 11.135 (interpolated between M3.5V and M4V); local slope dM_G/d(BP−RP) = 2.12.
- **Height above the MS: ΔM_G = 1.18 mag** (vs EEM); **1.41 mag** vs the median of the 1,299 100-pc stars with
  |BP−RP − 2.905| < 0.05 (that median is 0.24 mag fainter than EEM).
- MS width at this colour (100-pc sample, robust σ after removing the slope): **0.41 mag**; total uncertainty on
  ΔM_G (MS width ⊕ colour ⊕ parallax) = **0.41 mag**. Parallax contributes only 0.004 mag.
- **Superseded on 12 December 2026.** All DR3 stars in the colour interval give **1.0 % (133/13,463)**, excluding the target ([script](../../scripts/star/cmd_fraction.py), [counts](cmd_fraction.json)). The earlier 10 % sample gave 0.54 % (7/1299), and the same cut now gives 8/1354.
- In that earlier sample, 7/1299 100-pc stars at this colour lie ≥ 1.18 mag above the EEM sequence; 2.2 % lie ≥ 0.753 mag
  above it.
- Excess above the equal-mass-binary line (MS − 0.753): 0.42 mag (EEM) / 0.66 mag (100-pc median) → 1.0–1.6σ.
  So an unresolved equal-mass binary of *old* stars is disfavoured but not excluded by the CMD alone; a young single
  star or a young binary both fit.
- BHAC15 Gaia-band isochrones (file `BHAC15_iso.GAIA`, version dated 2020-08-10 on the authors' site; the Gaia passband
  version is not stated in the file) are **0.94 mag fainter than the empirical MS** at this colour (1 Gyr isochrone),
  i.e. model BP−RP colours of M4 dwarfs are too blue. Raw isochrone ages are therefore biased young; see §3.

Caption draft (fig_cmd.pdf): *Gaia DR3 colour–magnitude diagram. Grey: random 10 % of Gaia DR3 stars within 100 pc
(ϖ/σ > 10, RUWE < 1.4). Black solid: empirical dwarf sequence (Pecaut & Mamajek 2013, updated table); dashed: the
same shifted by −0.753 mag (equal-mass binaries). Blue: BHAC15 isochrones for 10, 20, 40 Myr and 1 Gyr (note the
models' known colour offset for M dwarfs: the 1-Gyr isochrone lies ~0.9 mag below the empirical sequence at
BP−RP ≈ 2.9). The red star is TIC 375035131 (error bars smaller than the symbol), 1.2 mag above the dwarf sequence.*

## 3. Stellar parameters for a young star

Script: `07_stellar_params.py` (Monte Carlo, 2×10⁵ draws); log `07_stellar_params.log`; tracks reader `bhac15.py`.

Method choices (stated explicitly):
- **Teff = 3220 ± 150 K** from BP−RP via the EEM dwarf colour–Teff table (3223 K; M3.5V–M4V). The ±150 K is an adopted
  uncertainty meant to cover the difference between dwarf and pre-main-sequence colour–Teff scales and colour
  systematics (we could not access the Pecaut & Mamajek 2013 young-star table: CDS was down). Cross-checks: TIC v8
  3226 ± 157 K; Gaia MSC 3328 K. GSP-Phot 3492 K is rejected (it fits A_G = 0.72 mag, implausible at 92 pc).
- **L_bol from Ks**: M_Ks = 6.088 ± 0.023; BC_Ks = BC_V + (V−Ks) from the EEM table at the star's BP−RP = 2.736,
  with an adopted ±0.10 mag uncertainty; M_bol,☉ = 4.74. **L = 0.0233 (+0.0023/−0.0021) L☉.** From J instead
  (BC_J = 1.901): 0.0238 L☉. TIC v8 lists 0.0181 L☉ (computed from its main-sequence R, Teff); FLAME 0.037 L☉ is
  inflated by the spurious extinction. Use **L★ = 0.023 ± 0.002 L☉** for insolation.
- **R (Stefan–Boltzmann) = 0.489 (+0.055/−0.048) R☉** (single star). If an equal-mass binary: 0.346 (+0.039/−0.034) R☉ each.
  TIC (main-sequence M_Ks–R relation): 0.431 ± 0.013 R☉ — smaller because the relation assumes a main-sequence star.
- **Mass and age from BHAC15 tracks** (linear interpolation in log Teff–log L over masses 0.10–0.5 M☉, ages ≤ 2 Gyr):
  - single star: **M = 0.18 (+0.10/−0.07) M☉, age = 15 (+20/−8) Myr** (95 % range 4–93 Myr);
  - equal-mass binary (each L/2): M = 0.17 (+0.10/−0.06) M☉ each, age = 33 (+73/−20) Myr (95 %: 7–420 Myr).
- **Ages from the Gaia CMD with BHAC15 isochrones:** raw model colours: 14 Myr (single), 26 Myr (equal-mass binary).
  "Differential" ages (observed height above the empirical MS matched to each isochrone's height above the model
  1-Gyr isochrone, which removes the model colour offset to first order): single star 34 Myr (ΔM_G = 1.18) or 25 Myr
  (ΔM_G = 1.41), range 22–61 Myr for ΔM_G ± 1σ; equal-mass binary 73–105 Myr. HR-diagram differential age (log L
  excess 0.48 dex over the EEM sequence at 3223 K): 32 Myr single, 94 Myr binary.
- **Summary for the paper:** single-star isochronal age ≈ 15–35 Myr (systematics dominate; BHAC15 only, non-magnetic),
  fully consistent with the Car-Ext/Columba/χ¹ For Li-depletion age of 33.7 (+2.0/−1.9) Myr (Luhman 2024). If the star
  were an unresolved equal-mass binary the age would be ~30–100 Myr — still young. Magnetic models are known to give
  older ages / higher masses for young M dwarfs (Feiden 2016); we did not run them.
- **Stellar density:**
  - (a) TIC main-sequence values (M = 0.426 ± 0.020, R = 0.431 ± 0.013): **ρ★ = 7.5 ± 0.8 g cm⁻³** (TIC: 5.33 ρ☉).
  - (b) young single-star solution (BHAC15 mass, SB radius, correlated draws): **ρ★ = 2.2 (+2.2/−1.2) g cm⁻³**.
  - (c) host = one component of an equal-mass binary: ρ★ = 5.6 (+6.5/−2.9) g cm⁻³.
  (The large asymmetric error in (b) is dominated by the ±150 K Teff uncertainty, which enters both M and R.)
- **Insolation for P = 3.962060 d:** young single star: a = 0.0277 (+0.0042/−0.0039) au, S = 30 (+11/−8) S⊕,
  T_eq(A = 0, full redistribution) = 653 (+55/−46) K. With TIC MS values: a = 0.0369 au, S = 13.3 S⊕, T_eq = 532 K.
  (The transit analysis fits a/R★ separately.)

## 4. Kinematics and youth (BANYAN Σ)

**Gaia DR4 update, 12 December 2026.** The [archival cross-check](../external/README.md) finds a single-star velocity of 20.79 ± 4.24 km/s with an outlier score of 0.45 and no systemic velocity solution. Both astrometry-only predictions are compatible with it at the quoted precision. The BANYAN calculations below retain DR3 astrometry without RV. DR4 RUWE is 1.004. The SOLARLIKE variability label supplies no new reliable rotation period.

Scripts: `04_banyan.py` (target, co-mover), `05_banyan_calib.py` (calibration), `12_uvw_rvgrid.py` (UVW, RV grid).
Inputs: Gaia DR3 ra, dec, pmra, pmdec (+errors), parallax (+error); **no RV**. Package: `banyan_sigma`
0.1.dev60 (installed in the venv; github jgagneastro/banyan_sigma). The default parameter file is the MOCAdb model set
of Gagné et al. (2026, ApJS 287, 8; arXiv:2602.15695; 7,697 hypotheses incl. FIELD); the original 2018 models
(27 groups + field) ship in `data/as_bsigma_paper/` and were run as `custom_models`.

**SDSS spectrum, 13 December 2026.** [An archival SDSS-V spectrum](../external/README.md#sdss-v-spectra) gives spectral type M4.0, Hα emission of 5.6 ± 0.3 Å, no detectable lithium and weak Na I absorption. The Na I strength resembles that of candidate members of 30–60 Myr groups. It favours low gravity but leaves multiplicity open. At the measured luminosity, [our interpolation of the BHAC15 tracks](14_lithium.log) gives 99.2% of the initial lithium at 15 Myr and 90% depletion at 21.6 Myr (20.7–23.7 Myr within the luminosity error). In these models the missing line favours the 30–45 Myr solutions over the free-age value near 15 Myr. The models are not the whole story: 15 of 46 Lower Centaurus–Crux candidates (about 15 Myr) of the same colour have lithium strengths at or below 0.132 Å. This is a comparison of strengths, independent of each star’s detection threshold.

### 4.1 Target, no RV
| Model set | P(field) | Hypotheses > 0.1 % (P; optimal RV ± σ km/s) | Best |
|---|---|---|---|
| MOCAdb 2026 (default) | 0.023 % | CPL8 60.3 % (21.5 ± 1.2); FCCN 19.3 % (22.0 ± 0.6); CAR 9.3 % (22.2 ± 0.6); GRSCOS2 6.5 % (22.2 ± 0.5); AUSC 3.8 % (21.8 ± 0.6); FORH 0.47 % (21.2 ± 0.5); COL 0.19 % (21.3 ± 0.6) | CPL8 |
| Gagné 2018 (original) | **42.5 %** | CAR 56.8 % (24.7 ± 0.7); CARN 0.61 % (15.0 ± 1.2) | CAR |

Optimal distance 91.56 ± 0.16 pc for all hypotheses. UVW at the CPL8 optimal RV (21.5 km/s), heliocentric, BANYAN
convention (U toward Galactic centre): (U, V, W) = (−11.56, −22.21, −4.38) km/s; XYZ = (3.4, −82.7, −39.2) pc.

arXiv:2602.15695 (verified via the arXiv API) is Gagné et al., "The Montreal Open Clusters and Associations (MOCA)
Database: A Census of Nearby Associations, Open Clusters, and Young Substellar Objects within 500 pc of the Sun",
published as ApJS 287, 8 (2026ApJS..287....8G); it describes the updated BANYAN Σ models (8,125 associations in the
paper; 7,697 hypothesis names in the installed parameter file) and lists all association IDs with ages in its Table
"List of Associations Considered in this Work". The BANYAN parameter file itself only contains the short IDs.
Group identities and literature ages (from that table, arXiv source `tables/all_associations.tex`, ages as listed
there; original references verified in ADS):
| ID | Name | MOCAdb age (Myr) | Discovery / age reference |
|---|---|---|---|
| CPL8 | Platais 8 corona | ~60 | Gagné et al. 2021 (ApJL 915, L29) / Platais et al. 1998 (AJ 116, 2423) |
| FCCN | FORH–Carina–Columba node of the Austral Complex (flag "Real = ?") | 29.2 ± 4.5 | Kerr et al. 2022 (ApJ 941, 143) |
| CAR | Carina association | 33.7 (+2.0/−1.9) | Torres et al. 2008 / age: MOCAdb cites bibcode 2024AJ....167...19L, which is an unrelated IC 348 paper; the number is the Car-Ext/Col/χ¹For LDB age of Luhman 2024 (AJ 168, 159; verified in its arXiv source) |
| GRSCOS2 | Greater Scorpius–Centaurus subgroup 2 | 43.2 | Kerr et al. 2021 (ApJ 917, 23) |
| AUSC | Austral Complex | "25–660" as printed (probably a typo) | Kerr et al. 2022 |
| FORH | Fornax–Horologium | 32.4 ± 1.3 | Kerr et al. 2022 |
| COL | Columba | 33.7 (+2.0/−1.9) | Torres et al. 2008 / Luhman 2024 (same caveat as CAR) |
| CARN | Carina-Near | 200 | Zuckerman et al. 2006 (ApJ 649, L115) |

All the high-probability hypotheses are parts of the same Carina/Columba/Platais 8/Austral-Complex structure
(Gagné et al. 2021; Kerr et al. 2022; Luhman 2024), so the sub-group split is not meaningful without an RV; the
predicted RVs of all MOCAdb hypotheses cluster at **21–22 km/s**, while the 2018 CAR model predicts 24.7 ± 0.7 km/s.

### 4.2 Co-moving Car-Ext member (Gaia RV available)
Gaia DR3 5478220654222534016: MOCAdb models P(field) = 0.10 % (CPL8 73.7 %, optimal RV 20.7) with its Gaia RV;
2018 models P(field) = 89.8 % without RV and 99.96 % with its RV (its RV 20.4 ± 0.8 is 4σ from the 2018 CAR prediction
of 24.7). I.e. the 2018 CAR model does not describe this part of Car-Ext well, which is a plausible reason why the
2018 models give the target a high field probability.

### 4.3 Calibration of the "young" probability (how often do random field stars get P(field) ≈ 0?)
Script `05_banyan_calib.py` (+ `05b_calib_summary.py`); table `banyan_calib_25deg.csv`; logs `05_banyan_calib.log`,
`05b_calib_summary.log`. Comparison sample: Gaia DR3 stars within 25° of the target with 9.5 < ϖ < 12.5 mas,
ϖ/σ > 10, RUWE < 1.4 (5,659 stars; random subsample of 2,000 used because one MOCAdb-model call takes ~3–9 min).
Same inputs as for the target (no RVs).

| Comparison set | N | P(field) ≤ target's, MOCAdb (≤ 2.3×10⁻⁴) | P(field) ≤ target's, 2018 (≤ 0.425) | both |
|---|---|---|---|---|
| all stars | 2000 | 9 (0.45 %) | 91 (4.6 %) | 6 (0.30 %) |
| 1.5 < BP−RP < 3.5 on/below the EEM MS (mostly old) | 809 | 1 (0.12 %) | 17 (2.1 %) | 0 |
| 1.5 < BP−RP < 3.5, > 0.75 mag above the EEM MS | 55 | 2 (3.6 %) | 15 (27 %) | 0 |

Other fractions (all 2000): P(field) < 10⁻³: 2.4 % (MOCAdb), 0.1 % (2018); P(field) < 0.5: 21 % (MOCAdb), 4.9 % (2018).
Interpretation: with either model set the target's kinematics are in the young-looking tail of the local field
population (top ~0.5 % with MOCAdb models, top ~5 % with 2018 models); the MOCAdb models assign low field
probabilities much more readily (21 % of all stars get P(field) < 0.5), so their 99.98 % should not be read as a
calibrated probability. Combined with the CMD position (top 1.0% at this colour, 133 of 13,463 other stars within 100 pc), the published
memberships and the activity, youth is well supported; the specific association remains to be confirmed with an RV.

### 4.4 UVW for plausible RVs and RV test
Script `12_uvw_rvgrid.py`, log `12_uvw_rvgrid.log`, tables `banyan_rvgrid_*.csv`. Heliocentric (not LSR), U toward
the Galactic centre (astropy Galactic frame; agrees with BANYAN's own UVW to < 0.05 km/s). XYZ = (3.4, −82.7, −39.2) pc.
Astrometric errors contribute < 0.1 km/s; RV dominates (U, V, W change by +0.04, −0.90, −0.43 km/s per +1 km/s).

| assumed RV (km/s) | 14 | 18 | 20 | 21 | 22 | 23 | 24 | 26 | 28 |
|---|---|---|---|---|---|---|---|---|---|
| U | −11.83 | −11.68 | −11.60 | −11.57 | −11.53 | −11.49 | −11.46 | −11.38 | −11.31 |
| V | −15.43 | −19.04 | −20.85 | −21.75 | −22.65 | −23.56 | −24.46 | −26.26 | −28.07 |
| W | −1.18 | −2.89 | −3.74 | −4.17 | −4.60 | −5.02 | −5.45 | −6.31 | −7.16 |
| P(field), 2018 models | 0.87 | 0.97 | 0.99 | 0.91 | 0.57 | 0.23 | 0.12 | 0.17 | 0.81 |
| P(CAR), 2018 models | 0.00 | 0.00 | 0.01 | 0.09 | 0.43 | 0.77 | 0.88 | 0.83 | 0.19 |
| P(field), MOCAdb models | 0.059 | 0.007 | 6e-4 | 3e-4 | 2e-4 | 3e-4 | 1e-3 | 0.014 | 0.033 |
| best MOCAdb hypothesis | CPL8 | CPL8 | CPL8 | CPL8 | CPL8 (0.53) | CPL8 | CPL8 | CPL8 | CPL8 |
(RV uncertainty assumed 1 km/s; full grid 10–32 km/s in the csv files.)

Model centres for comparison (UVW in km/s; for multi-component MOCAdb models the unweighted mean of the Gaussian
components): 2018 CAR (−10.8, −21.9, −5.7), COL (−11.9, −21.3, −5.7), THA (−9.8, −20.9, −1.0); MOCAdb CAR
(−10.8, −22.0, −5.2), CPL8 (−10.9, −21.8, −3.6), FCCN (−11.5, −21.9, −4.4), GRSCOS2 (−11.3, −22.8, −4.1).

**RV test:** the MOCAdb models predict RV ≈ 21–22 km/s (the co-moving Car-Ext member has Gaia RV 20.4 ± 0.8 km/s),
the 2018 CAR model 24.7 ± 0.7 km/s. An RV within ~19–26 km/s would support membership in the Carina/Car-Ext
complex. Note that the MOCAdb CPL8 model is permissive: P(field) stays < 6 % for any RV between 14 and 28 km/s, so
a measured RV in that range would not by itself discriminate strongly under those models; the 2018 CAR model only
favours membership for RV ≈ 22.5–27 km/s.

The astrometry-only classifications above leave membership provisional. The [velocity and lithium checks](../external/README.md#sdss-v-spectra) still leave a need for precise multi-epoch velocities.

## 5. Rotation and activity (SPOC 2-min PDCSAP, 41 sectors, 2018–2026)

Script: `06_rotation.py`; tables `rotation_per_sector.csv`, `flare_candidates.csv`; log `06_rotation.log`;
figure script `09_fig_rotation.py`.

Method: QUALITY = 0 cadences; flux / median; flares flagged (see below) and masked (−10 min/+60 min); astropy
Lomb–Scargle on 0.05–12 d; per-sector P = highest peak, σ_P = HWHM of the peak (≈0.014 d; conservative);
2-harmonic Fourier fit at P_rot for the amplitude ("half peak-to-peak" of that model). PDCSAP fluxes are already
corrected for crowding (CROWDSAP 0.69–0.90).

- **P_rot = 0.9281 d (median of 41 sectors); sector-to-sector scatter 0.0012 d**; error of the mean 0.0002 d.
  Highest peak at P_rot in 37 sectors and at P_rot/2 (0.464 d, double-dip light curve) in S94–S97; in those the
  2-harmonic fit at 2 × P gives 0.9268–0.9281 d.
  Per epoch: 2018–19 (S1–13) 0.9286 ± 0.0011; 2020–21 (S27–39) 0.9281 ± 0.0006; 2023 (S62–69) 0.9266 ± 0.0017;
  2024–26 (S87–98) 0.9276 ± 0.0011 d. Consistent with Ramsay et al. 2024 (median 0.928 d) and Günther et al. 2020
  (0.9288 d, S2).
- **Amplitude** (half peak-to-peak of the 2-harmonic model): median 0.65 %, range 0.38–1.48 %; per epoch medians
  0.63 % (2018–19), 1.17 % (2020–21), 0.51 % (2023), 0.64 % (2024–26) → peak-to-peak ≈ 1–3 %. The earlier "~3 %
  amplitude" corresponds to the peak-to-peak in 2020–21 only.
- Peak LS power per sector 0.07–0.58.
- **Flares:** residuals from a 2-h running median; robust σ (1.4826 × MAD) ≈ 0.72–0.96 % per 2-min point; a candidate =
  ≥ 3 consecutive cadences > 3σ (events < 10 min apart merged). **151 candidates in 894.0 d → 0.169 ± 0.014 d⁻¹
  (~62 yr⁻¹)**; this corresponds to flares with peak ≳ 2.5 % of the (crowding-corrected) stellar flux. Peak amplitude
  median 5.8 %, 90th percentile 16 %, max 45 %. Rate with peak > 5 %: 0.10 d⁻¹; > 10 %: 0.044 d⁻¹.
  False-alarm check: the same criterion applied to negative excursions finds 2 events (vs 151), so contamination of
  the sample by noise is ~1 %. Günther et al. (2020) found 10 flares in S2 alone (different method); our S2 count is 4,
  so our threshold is conservative and the rate is a lower limit for small flares. No flare energies computed.
- Interpretation: a 0.93-d period places the star among the rapidly rotating mid-M dwarfs. From W velocities and
  age–velocity relations, Newton et al. (2016, abstract) estimate that mid-to-late M dwarfs with P < 10 d have ages of
  on average < 2 Gyr (vs ~5 Gyr for P > 70 d); Newton et al. (2017) find a sharp mass–period boundary between active
  and inactive M dwarfs, with rapid rotators Hα-active and saturated. So rotation and flaring are **consistent with**
  youth (age ≲ 2 Gyr on average for such rotators) but do not by themselves imply an age of tens of Myr. The typical
  semi-amplitude in Newton et al. 2016 (0.5–1 %) is similar to ours. (Statements checked against the ADS abstracts.)

Caption draft (fig_rotation.pdf): *Rotation of TIC 375035131 from SPOC 2-min PDCSAP photometry. (a) Lomb–Scargle
periodograms of all 41 sectors (grey) with Sector 30 highlighted (blue); the dotted line marks 0.928 d. (b) Sector 30
phase-folded on its rotation period (grey: 2-min data with flares removed; blue: 50 phase bins). (c) Per-sector
rotation period (error bars: half width at half maximum of the periodogram peak; open symbols: sectors where the
highest peak is at P_rot/2 and P is doubled). (d) Half peak-to-peak amplitude of a two-harmonic fit per sector.*

## 6. Prior literature / catalogue status

### 6.1 Literature mentioning the star (SIMBAD bibliography via the CfA mirror + VizieR CfA mirror; CDS Strasbourg down)
SIMBAD (UCAC4 138-008296; otype Er*) lists 6 papers; I checked each catalogue row via VizieR (`11_vizier.sh`):
| Paper | What it says about TIC 375035131 |
|---|---|
| Kounkel & Covey 2019, AJ 158, 122 | member of **Theia 113** (183 stars; group mean log age 7.63 ≈ 43 Myr) |
| Günther et al. 2020, AJ 159, 60 | flare star, S2: 10 flares, max amplitude 0.17, P_rot 0.9288 d (TIC Teff 3226 K) |
| Kaltenegger et al. 2021, AJ 161, 233 | The [revised TESS Habitable Zone Catalog](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/161/233/table3&TIC=375035131) lists TIC 375035131 and Gaia 5477414712199334016 in Table 3. |
| Lee et al. 2022, MNRAS 511, 6179 | Table B1 "new highly likely members of NYMGs identified without Gaia EDR3 RV": **Carina**, ΣP_kin = 99.903 %, P_kin = 91.767 % (BAMG code), Youth(CMD) = 0.966, Youth(NUV) = 1.0 (GALEX NUV = 21.36 AB) |
| Ramsay, Hakala & Doyle 2024, A&A 689, A288 | Table 2 ("29 low mass stars which show a significant variability in their rotational amplitude"): `375035131 & 99.647221 & -62.560617 & 14.77 & 13.85 & 10.0 & 2.90 & 0.928 & 1.09 & 5.56 & 370 & 3.5` = TIC, RA, Dec, G, i, M_G, BP−RP, median P (d), RUWE, V−Ks, τ_c (d), predicted cycle length 3.5 yr (Irving et al. 2023 relation). The paper notes these 29 stars lie on the red/luminous side of the lower MS ("may imply the stars are younger ... or they are members of binaries"). Verified in arXiv:2407.07607 source. |
| Luhman 2024, AJ 168, 159 | Table 3 adopted member of **Car-Ext** (Carina-Extended; closest fringe = Carina; densest part = Platais 8 / "a Car"); no spectral type, no Li, no RV listed; no IR excess; eRASS1 X-ray counterpart. Li-depletion age Car-Ext/Columba/χ¹ For = 33.7 (+2.0/−1.9) Myr (EAGLES). |

ADS full-text search for "TIC 375035131", "375035131", "06383532-6233382", "5477414712199334016": see §6.3.
The target is **not** in the MOCAdb paper's printed tables (grep of the arXiv source); I did not query the MOCAdb
database itself.

### 6.2 TESS GI programmes requesting 2-min data (HEASARC per-sector GI target lists GI_Sxxx.csv, S1–S111)
Script `10_tess_gi.sh`; output `tess_gi_programs.txt`. The target is in the 2-min GI lists of exactly the 41 sectors
with SPOC 2-min data (no 20-s requests found):
| Sectors | Programmes (PI; title) |
|---|---|
| S1–S13 (Cycle 1) | G011180 (Dressing; "Differential Planet Occurrence Rates For Cool Dwarfs") |
| S27, S29–S37, S39 (Cycle 3) | G03202 (Paudel; flares on low-mass stars with 20-s data), G03052 (Doyle; rotation, activity and stellar cycles in low-mass stars) |
| S62–S69 (Cycle 5) | G05105 (Davenport; "Characterizing Activity Cycles With Flares From TESS"), G05106 (Gillen; "Planets And Stellar Activity Through Time ...", young stars in 93 associations) |
| S87, S89, S90, S93–S96 (Cycle 7) | G07089 (Gillen; same title), G07036 (Wainer; activity cycles with flares) |
| S97, S98 (Cycle 8) | G08046 (Battley; same title as Gillen's), G08158 (Rapetti; star–planet interactions), G08137 (Feinstein; hot Jupiter progenitors) |
PI names/titles from heasarc.gsfc.nasa.gov/docs/tess/approved-programs.html; target presence also confirmed in the
programme target files G05106.txt, G07089.txt, G08046.txt.

### 6.3 ADS searches
ADS full-text queries (anonymous token, 2026-12-10) for "375035131", "06383532-6233382", "5477414712199334016",
"UCAC4 138-008296", "J06383532": **0 hits each**. Sanity check: full:"TIC 150428135" returns 8 papers, so the search
works, but ADS evidently does not index table contents (the star is in tables of Ramsay+2024, Lee+2022, Luhman 2024,
Günther+2020, Kounkel & Covey 2019 — found via SIMBAD instead). No paper discussing a transit signal or planet
candidate for this star was found (ADS, SIMBAD bibliography). See the [catalogue checks](../external/README.md) for ExoFOP results.

## 7. Methods summary

*Host star.* We took astrometry and photometry from Gaia DR3 (Gaia Collaboration et al. 2023), 2MASS and AllWISE
photometry via the Gaia DR3 best-neighbour crossmatch, and catalogue parameters from TIC v8 (Stassun et al. 2019).
TIC 375035131 (Gaia DR3 5477414712199334016) lies at 91.56 ± 0.16 pc, has RUWE = 1.09, ipd_frac_multi_peak = 0 and a
normal BP/RP flux excess (Riello et al. 2021), and has no Gaia DR3 neighbour within 5″. We neglect extinction. In the
Gaia colour–magnitude diagram the star (M_G = 9.96, BP−RP = 2.90) lies 1.2 mag above the empirical dwarf sequence of
Pecaut & Mamajek (2013; updated online table), i.e. 0.4 mag above the equal-mass-binary sequence, where the local
width of the 100-pc field sequence is ≈0.4 mag. Because main-sequence colour–radius and magnitude–mass relations are
not appropriate for such an over-luminous star, we derived its luminosity from K_s with the bolometric correction of
the Pecaut & Mamajek table (L★ = 0.023 ± 0.002 L☉), adopted T_eff = 3220 ± 150 K from its BP−RP colour (the generous
uncertainty covers differences between dwarf and pre-main-sequence temperature scales), and obtained R★ = 0.49 ± 0.05 R☉
from the Stefan–Boltzmann law. Interpolating the BHAC15 evolutionary tracks (Baraffe et al. 2015) in (T_eff, L★) gives
M★ ≈ 0.18 (+0.10/−0.07) M☉ and an age of ~15 Myr (≈30 Myr when the models' offset from the empirical main sequence is
removed), and hence ρ★ = 2.2 (+2.2/−1.2) g cm⁻³, compared with 7.5 ± 0.8 g cm⁻³ implied by the TIC main-sequence
values. The star has previously been assigned, on the basis of Gaia astrometry without a radial velocity, to the
Carina association (Lee et al. 2022) and to the Carina-Extended association (Luhman 2024), whose lithium-depletion age
is 33.7 (+2.0/−1.9) Myr, as well as to the Theia 113 string (Kounkel & Covey 2019). BANYAN Σ gives a field probability
of 0.02 % with the current models (Gagné et al. 2026; best hypothesis the Platais 8 corona, predicted RV 21.5 km s⁻¹)
but 43 % with the original models (Gagné et al. 2018; Carina 57 %); among 2,000 random Gaia DR3 stars at the same
distance within 25° of the target, 0.45 % and 4.6 %, respectively, reach field probabilities as low as these. We
therefore regard membership in the Carina/Car-Ext complex as probable but unconfirmed pending precise multi-epoch radial velocities. In the SPOC 2-min light curves the median P_rot is 0.9281 d across 41 sectors
(2018–2026), with an amplitude that varies between 0.4 and 1.5 % (half peak-to-peak) and ~0.17 flares per day with peak amplitude ≳ 2.5 %.
Ramsay et al. (2024) also found that the amplitude varies. Rapid rotation and flaring are consistent with youth
(Newton et al. 2016, 2017) but are not precise age indicators for a mid-M dwarf.

## 8. Figures
- `paper/figures/fig_cmd.pdf` — Gaia DR3 CMD (caption in §2). Preview: `out/star/fig_cmd_preview.png`.
- `paper/figures/fig_rotation.pdf` — periodograms, folded light curve, P_rot and amplitude vs time (caption in §5).
  Preview: `out/star/fig_rotation_preview.png`.

## 9. References
| Reference | Bibcode | arXiv | Used for |
|---|---|---|---|
| Gaia Collaboration, Vallenari et al. 2023, A&A 674, A1 | 2023A&A...674A...1G | 2208.00211 | Gaia DR3 |
| Lindegren et al. 2021, A&A 649, A2 | 2021A&A...649A...2L | 2012.03380 | RUWE/astrometry, parallax ZP |
| Riello et al. 2021, A&A 649, A3 | 2021A&A...649A...3R | 2012.01916 | corrected BP/RP excess C* |
| Bailer-Jones et al. 2021, AJ 161, 147 | 2021AJ....161..147B | 2012.05220 | geometric distance (via Luhman table) |
| Stassun et al. 2019, AJ 158, 138 | 2019AJ....158..138S | 1905.10694 | TIC v8 |
| Pecaut & Mamajek 2013, ApJS 208, 9 | 2013ApJS..208....9P | 1307.2657 | dwarf sequence, colour–Teff, BCs (online table v2022.04.16) |
| Baraffe et al. 2015, A&A 577, A42 | 2015A&A...577A..42B | 1503.04107 | BHAC15 tracks/isochrones |
| Feiden 2016, A&A 593, A99 | 2016A&A...593A..99F | 1604.08036 | magnetic models give older ages (caveat) |
| Mann et al. 2015, ApJ 804, 64 | 2015ApJ...804...64M | 1501.01635 | (background for TIC cool-dwarf relations; not used directly) |
| Gagné et al. 2018, ApJ 856, 23 | 2018ApJ...856...23G | 1801.09051 | BANYAN Σ (original models) |
| Gagné et al. 2026, ApJS 287, 8 | 2026ApJS..287....8G | 2602.15695 | MOCAdb; current BANYAN Σ models; group list/ages |
| Gagné et al. 2021, ApJL 915, L29 | 2021ApJ...915L..29G | 2106.11873 | Platais 8 corona / Carina–Columba link |
| Platais et al. 1998, AJ 116, 2423 | 1998AJ....116.2423P | — | Platais 8 (age ~60 Myr as listed in MOCAdb) |
| Kerr et al. 2021, ApJ 917, 23 (SPYGLASS I) | 2021ApJ...917...23K | 2105.09338 | Greater Sco-Cen subgroups (GRSCOS2) |
| Kerr et al. 2022, ApJ 941, 143 (SPYGLASS III) | 2022ApJ...941..143K | 2211.00123 | Austral Complex, FORH, FCCN |
| Torres et al. 2008, Handbook of SF Regions II, 757 | 2008hsf2.book..757T | — | Carina, Columba definitions |
| Zuckerman et al. 2006, ApJL 649, L115 | 2006ApJ...649L.115Z | — | Carina-Near |
| Luhman 2024, AJ 168, 159 | 2024AJ....168..159L | 2409.06092 | Car-Ext membership; 33.7 Myr LDB age |
| Lee et al. 2022, MNRAS 511, 6179 | 2022MNRAS.511.6179L | 2202.02699 | Carina membership (no RV) |
| Kounkel & Covey 2019, AJ 158, 122 | 2019AJ....158..122K | 1907.07709 | Theia 113 |
| Günther et al. 2020, AJ 159, 60 | 2020AJ....159...60G | 1901.00443 | earlier flare detection, P_rot |
| Kaltenegger et al. 2021, AJ 161, 233 | 2021AJ....161..233K | 2101.07898 | listed in SIMBAD bibliography (TESS HZ catalogue) |
| Ramsay, Hakala & Doyle 2024, A&A 689, A288 | 2024A&A...689A.288R | 2407.07607 | variable rotational amplitude; P = 0.928 d |
| Newton et al. 2016, ApJ 821, 93 | 2016ApJ...821...93N | 1511.00957 | M-dwarf rotation vs age |
| Newton et al. 2017, ApJ 834, 85 | 2017ApJ...834...85N | 1611.03509 | rotation–Hα activity |
| Merloni et al. 2024, A&A 682, A34 | 2024A&A...682A..34M | 2401.17274 | eRASS1 X-ray catalogue |
Software: astropy (LombScargle, coordinates), astroquery, banyan_sigma (github jgagneastro/banyan_sigma), numpy,
scipy, pandas, matplotlib.

## 10. Limitations
- CDS Strasbourg (SIMBAD, VizieR) was down; used the CfA mirrors (simbad.harvard.edu, vizier.cfa.harvard.edu).
  Pecaut & Mamajek 2013 young-star table (J/ApJS/208/9) not retrieved → no young-star colour–Teff/BC scale applied.
- The Gaia passband version of the BHAC15 `GAIA` isochrone file is undocumented; magnetic (Feiden 2016) models not run.
- Velocities from Gaia DR4 and SDSS agree but have errors near 4 km/s. The SDSS spectrum gives type M4.0 and a lithium limit of 0.4 Å. Higher resolution would tighten both.
- Flare energies not computed; flare detection threshold is conservative.
