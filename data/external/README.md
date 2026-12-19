# Independent observations and catalogue checks for TIC 375035131

Archive checks dated 12 December 2026 include a 13 December supplement for Gaia and observing windows. Run the following from the repository root with Python, NumPy, Astropy and astropy-healpix. The calculation works offline. The reference environment used Python 3.13.5, NumPy 2.5.5, Astropy 8.0.3, astropy-healpix 2.0.1 and astropy-iers-data 0.2026.12.7.0.34.41. Earth orientation predictions may change slightly between versions.

```bash
python scripts/external/check.py > local-results.json
diff -u data/external/results.json local-results.json
```

[The results](results.json) use the Table 4 circular, non-grazing ephemeris and [10,360 paired posterior draws](../fit/post_2min_pw_bw03_all_null_ng.npz). The calculations below do not change the TESS fits.

## Gaia

[Additional DR4 fields](dr4_environment.json) were retrieved on 13 December for source 5477414712199334016. Query the indicated Gaia tables with the same source ID below. The [flag definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html) indicates consistency with a single point source for flag 0. The [source environment analysis](https://arxiv.org/abs/2612.03779) describes detection limits. The 61 matched astrometric transits and RUWE 1.004 give context for that classification. Detection completeness varies with separation and contrast. The [low-mass star catalogue](https://arxiv.org/abs/2612.03434) lists CPL8 as the best hypothesis with a score of 0.99976. The catalogue describes a best-group probability, but the numerical agreement with the sum over groups leaves its interpretation uncertain. Our [replay of the 2026 BANYAN Σ models](banyan_dr4.json) on the DR4 astrometry gives 0.99976 for all young associations together and 60.5% for CPL8 itself. The catalogue data overlap the evidence used for the DR3 membership analysis and supply no independent age.

The injection tests in the source environment analysis give the contrast at which half of the companions are recovered. [Our values](gaia_sensitivity.csv) for primaries of G = 13.5–15.5 are digitised from the pixels of Figure 2, using the axis ticks for calibration and the colours of the three curves. They range from 3.9 to 4.6 mag between 0.4 and 1.45 arcsec and fall to 3.2 mag at 0.25 arcsec. Reading errors are about 0.1 mag beyond 0.25 arcsec and larger inside. These averages are not a contrast curve for this star.

Query [ESA TAP](https://gea.esac.esa.int/tap-server/tap/sync) with the following template. The CSV names are the table names. Keep the 64-bit identifier as a string or integer throughout.

```sql
SELECT * FROM gaiadr4.gaia_source WHERE source_id = 5477414712199334016
```

Repeat for `all_source_rvs`, `all_source_flags`, `vari_classifier_result`, `vari_rotation_modulation`, `gaia_exoplanet_candidates` and `vari_planetary_transit`. The latter two returned headers only. Propagating the [DR3 position](../pix/gaia_dr3_180as.csv) with its proper motion to J2017.5 gives a 0.19 mas separation from the DR4 position. DR4 RUWE is 1.004. The SOLARLIKE label is a variability class. The classifier marks this source as used in training and there are zero valid rotation segments. We infer no new rotation period or age from this label. [The same flags for the three main neighbours](neighbour_flags.csv), queried on 19 December 2026, are all `NON_VARIABLE`:

```sql
SELECT source_id, phot_variable_flag, phot_variable_best_class FROM gaiadr4.all_source_flags
WHERE source_id IN (5477414712199334016, 5477414677839595776, 5477414673543374976, 5477414677839595136) ORDER BY source_id
```

The [DR4 RVS table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html) contains a valid single-star combined RV of 20.788 ± 4.236 km/s from 31 RVS visits. The two tables report the same measurement. The outlier score is 0.45, a classifier output with no assumed probability calibration. There is no systemic RV solution. None of the 31 measured [individual velocities](dr4_epochs_375035131.csv) passes the single-visit validity flag. The 13 entries outside the outlier mask reproduce the catalogue scatter of 99 km/s. We do not infer orbital variability or a companion mass from them. [Comparison stars](dr4_rv_scatter.csv) with similar properties show that such scatter is common: 369 of 3,946 (9%) have a robust scatter of at least 99.2 km/s. The query below returned all stars that meet its conditions on 13 December 2026, including the target.

```sql
SELECT source_id, rv_std_dev_robust FROM gaiadr4.all_source_rvs
WHERE grvs_mag BETWEEN 12.75 AND 13.05 AND rv_template_teff = 3700 AND rv_template_logg >= 4.5
  AND rv_nb_transits BETWEEN 24 AND 40 AND radial_velocity_single IS NOT NULL
```

Differences relative to the two astrometry-only BANYAN predictions divide the absolute residual by the quadrature sum of the quoted errors. This comparison assumes independent errors and ignores non-Gaussian outliers. The main BANYAN probabilities use no velocity. The [velocity section](#velocity) gives the values with it. The [epoch photometry](#gaia-epoch-photometry) was retrieved later, on 17 December.

## Gaia epoch photometry

[The table](dr4_epoch_photometry.csv) holds the DR4 epoch photometry of TIC 375035131, its three named neighbours and the faint TIC 737169485 (26″). It comes from the public [ESA bulk files](https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=9200/sector_001/), retrieved on 17 December 2026. ESA DataLink returned the same values for the target. [The aperture shares](aperture_shares.csv) give the fraction of the aperture flux that the PRF scene model assigns to each star, with CROWDSAP and FLFRCSAP from the SPOC headers. Run the test offline:

```bash
python scripts/external/gaia_neighbours.py > local/gaia.json
cmp local/gaia.json data/external/gaia_neighbours.json
python scripts/external/test_gaia_neighbours.py -v
```

Two epochs fall inside predicted transits (cycles −528 and −441, 25.6 and 19.8 minutes after mid-transit). [The results](gaia_neighbours.json) list the fade each neighbour would need, the measured change and the disagreement in σ. TESS measures the mean deficit in a 1.82-hour box over all transits. A V-shaped eclipse, or one in only one parity, must therefore be deeper to leave the same dip, and the script scales it accordingly.

| Neighbour | Fade needed, PRF model / lower limit | Measured | Scatter | Flat, every event | Other shapes and parities | Flat, half as deep in G | Lower limit, flat |
|---|---|---|---|---:|---:|---:|---:|
| TIC 375035134 | 2.4% / 0.94% | −0.47%, +0.73% | 1.22% | 2.8σ | 2.9–3.3σ | 1.5σ | 1.2σ |
| TIC 375035130 | 8.7% / 3.7% | −0.96%, −1.05% | 0.92% | 6.5σ | 6.6–7.6σ | 4.1σ | 3.4σ |
| TIC 375035137 | 0.51% / 0.03% | −0.00%, −0.05% | 0.07% | 6.2σ | 6.4–7.4σ | 3.9σ | none |

The scatter is the standard deviation of the epochs more than 2 hours from a predicted transit. The σ values assume that it is Gaussian and include the 11% error of the TESS depth. For TIC 375035134 a few outliers dominate the standard deviation, and a robust scatter (0.69%) gives 4.5σ instead of 2.8σ. With about 60 control epochs (46 separate visits), an empirical tail probability cannot fall below about 0.02. A blind version of this test used the lowest required depth of any sector and empirical tails. It found the same flux changes and called the result a partial test. The 2017 epoch of TIC 375035137 has an unusual processing flag (8756). The 2016 epoch alone gives 5.4σ. If both mid-transits come 1σ (8–9 minutes) early, the V-shaped eclipse gives 6.2, 5.9 and 2.6σ for TIC 375035130, 375035137 and 375035134. For TIC 375035130 the lower-limit fade gives 1.2σ if eclipses are half as deep in G. The 2016 epochs of the target show a flare (+38% in G, +138% in BP).

## Independent photometry

Use a 2.5 arcsec cone around ICRS (99.647286, −62.560481) deg in [IRSA Gator](https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query). The files contain the columns in their headers. Preserve leading zeros in flags. The repeated query matched the earlier extraction in all original NEOWISE columns and AllWISE times.

- [NEOWISE-R](https://doi.org/10.26131/IRSA144), table `neowiser_p1bs_psd`, is stored as `neowise.csv` with the IRSA separation in arcseconds. The 1,240 times are unique. Select `qual_frame > 0`, `ph_qual = AA`, `cc_flags = 0000`, `moon_masked = 00` and `saa_sep > 5`. For the sensitivity test also require `nb = 1` and both `w1frtr` and `w2frtr` equal to `0000`. Apply the [IRSA midpoint corrections](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) of −1.57 s before MJD 57196.47882488 and −0.57 s thereafter. Skipping these corrections leaves the quoted depths and counts unchanged.
- [AllWISE](https://doi.org/10.26131/IRSA134), table `allwise_p3as_mep`, is stored as `wise.csv`. We use the listed exposure midpoints only. Three of 106 fall in the nominal windows.
- [SkyMapper DR4](https://doi.org/10.25914/5M47-S621) was queried via [SkyMapper TAP](https://api.skymapper.nci.org.au/public/tap/sync). Select `object_id,raj2000,dej2000,gaia_dr3_id1` from `dr4.master` for object 471723540. Join `dr4.photometry` to `dr4.images` by image_id for that object, selecting the columns in `sky.csv`. Use the exposure start plus half the exposure duration at Siding Spring. All 22 exposure midpoints are outside the nominal windows, the closest by 3.096 h from the transit centre. See [Onken et al. 2024](https://doi.org/10.1017/pasa.2024.53) and the [survey credits](https://skymapper.anu.edu.au/how-to-cite/).

Convert MJD UTC to BJD TDB. WISE times use the geocentre. The nominal W1 and W2 mean flux deficits are −832 and +1394 ppm for 31 measurements in 29 cycles. The 16th–84th percentile count is 30–35 when period, epoch and duration vary jointly. For each phase shift recompute the median magnitude outside the shifted window in each visit (gaps over 15 d). Average the individual fractional flux deficits with equal weight. The 39 shifted windows sample correlated measurements. Their scaled MADs of 4837 and 4667 ppm describe sensitivity, with no Gaussian significance assigned. Stricter filtering leaves 28 points, with deficits −2124 and +8135 ppm and scaled MADs 4759 and 5293 ppm. The two bands share exposure times. Neither selection tests a 1 ppt dip with adequate precision.

## Survey coverage and observing opportunities

The [Nascimbeni LOPS2 maps](https://zenodo.org/records/14720127) are archived unchanged. The script checks the published MD5 hash, then evaluates each nested HEALPix region at its own resolution. The target lies in the full and 12-camera regions. The [ESASky TAP](https://sky.esa.int/esasky-tap/tap/sync) query below produced `pic.csv`. Its closest entry has a different Gaia ID and is 45.525 arcsec away. This query concerns the Guest Observer table at that date. It does not settle future selection or availability of data.

```sql
SELECT PICname,StarName,RAdeg,DEdeg,BOLnCameraObsNCAM_T
FROM catalogues.mv_plato_pic_target_go_fdw
WHERE 1=CONTAINS(POINT('ICRS',RAdeg,DEdeg),CIRCLE('ICRS',99.647286,-62.560481,0.2))
   OR StarName='Gaia DR3 5477414712199334016'
```

The January 2027 screening uses Siding Spring (149.07° E, 31.27° S, 1165 m), geometric altitudes, a one-minute grid over ±150 minutes, target above 30° and Sun below −18°. The script inverts the barycentric correction twice. The following midpoints have central 68% timing offsets of −6.5 to +7.2 minutes. These predictions assume a linear ephemeris and exclude weather, instrument and scheduling constraints.

| Date in UTC | Midpoint UTC | Minimum target altitude | Maximum solar altitude | Moon separation at midpoint |
|---|---|---:|---:|---:|
| 2027-01-17 | 14:43 | 39.1° | −22.6° | 96.2° |
| 2027-01-21 | 13:48 | 43.5° | −23.5° | 88.8° |

### Possible overlap with the 1.261-day signal

The [second search peak](../search/tic375035131_peaks.json) has a period of 1.261172012 d and an epoch of BTJD 1325.681167. For each primary event we propagate this clock to the nearest cycle and convert both times to UTC at Siding Spring. These are nominal predictions for a signal of uncertain origin. The timing interval above belongs to the primary alone.

| UTC date | Weaker midpoint | Weaker minus primary | Moon altitude | Illuminated fraction |
|---|---:|---:|---:|---:|
| 2027-01-17 | 14:50 | +7.8 min | −5.4° | 68.4% |
| 2027-01-21 | 09:39 | −249.3 min | 32.4° | 98.5% |

With nominal durations of 2.32 h and 1.49 h, the two dips could overlap on January 17. A combined dip could affect the measured depth and colour. Lunar values refer to the primary midpoint. The [offline calculation](../../scripts/external/check.py) uses the Sun–Moon angle and distances at the observatory.

## SDSS-V spectra

[SDSS Data Release 20](https://www.sdss.org/dr20/) contains one BOSS spectrum of TIC 375035131, taken on 10 March 2024 at Las Campanas because the star is an eROSITA source. [The catalogue values](sdss_dr20.json) come from SkyServer, queried on 13 December 2026. The SDSS M-dwarf classifier (`m_dwarf_type_boss_star`) gives spectral type M4.0, and the BOSS Net pipeline gives Teff = 3254 ± 34 K and log g = 4.77 ± 0.07. The file `spec-110344-60379-63050395939713401.fits` in [this directory](https://data.sdss.org/sas/dr20/spectro/boss/redux/v6_2_1/spectra/daily/full/110XXX/110344/60379/) matches the SHA-1 digest published by SDSS. [The extracted range](sdss_375035131.csv) covers 6450–8300 Å at rest in vacuum, next to the median spectra of field stars and Lower Centaurus–Crux candidates of the same colour. The `error` column gives the marginal standard deviation at fixed normalization. For an interpolation fraction a, it is the quadrature sum of (1 − a) times the left pixel error and a times the right pixel error. Flux and error have the same gaps. Adjacent resampled points share pixels and can have correlated errors.

### Line strengths

[This script](../../scripts/external/sdss_lines.py) measures three equivalent widths in the star and in 1,041 other M3.5–M4.5 dwarfs observed with the same telescope. Gaps in the spectra leave 1,011 of them with all three lines, and the comparison uses those. Positive values mean absorption. [The table](sdss_lines.csv) lists every star.

- **Windows.** Hα 6557.6–6571.6 Å, Li I 6706.0–6713.4 Å and Na I 8180–8201 Å, below a straight line between two side windows. Lithium is measured in the ratio to the median field star within 0.06 mag in BP−RP, which removes the molecular bands.
- **Errors.** Standard deviation over noisy copies of the spectrum (20,000 for the target, 400 for the others). Each copy gets independent noise in the original pixels and passes through the resampling and the two continuum medians. The errors leave out the calibration and the lithium template.
- **Groups.** BANYAN Σ with the 2018 models, Gaia DR3 astrometry and the SDSS velocity. Field stars have a field probability above 0.99 and candidate members a group probability above 0.9. The [published ages](https://arxiv.org/abs/1801.09051) are 15 Myr for Lower Centaurus–Crux (`LCC`), 35 Myr for Octans and 42–60 Myr for Carina, Columba, Tucana–Horologium, IC 2602 and Platais 8. These six form the group `30-60`, which also allows for the younger lithium age of Carina.
- **Samples.** `field` is a random draw of 600 from 3,539 field stars. `field_high` adds every field star within 0.1 mag in colour and more than 0.4 mag above the dwarf sequence. The rows with height limits above 0.4 mag use both, so they count all field stars of the survey sample. No Columba member falls in the colour range.

| Within 0.1 mag in BP−RP | Stars | Na I (Å) | As weak as the target | Li I (Å) |
|---|---:|---:|---:|---:|
| TIC 375035131 | 1 | 3.15 ± 0.26 | | 0.13 ± 0.16 |
| Random field stars | 291 | 4.19 | 8 | 0.01 |
| Field stars less than 0.5 mag above the sequence | 248 | 4.22 | 1 | 0.00 |
| Field stars 0.5–1 mag above the sequence | 173 | 4.15 | 3 | 0.03 |
| Field stars 1–1.4 mag above the sequence | 57 | 3.82 | 7 | 0.02 |
| Candidate members of 30–60 Myr groups | 26 | 3.49 | 5 | 0.06 |
| The same, more than 0.5 mag above the sequence | 19 | 3.38 | 5 | 0.06 |
| Upper Centaurus–Lupus and Upper CrA, 10–16 Myr | 17 | 2.62 | 16 | 0.19 |
| Lower Centaurus–Crux, 15 Myr | 46 | 2.49 | 43 | 0.50 |

"As weak" compares Na I after removing the trend of the field stars with colour. The field stars scatter by 0.15 Å in lithium and 0.37 Å in Na I. They come from many exposures, so this includes calibration and telluric residuals. The lithium limit of 0.4 Å is the measured value plus 1.645 times the larger of the simulated error and field scatter, a one-sided Gaussian limit.

Limits of this comparison:

- Seven of the eight weak random field stars lie more than 1 mag above the dwarf sequence. They may be young stars that the kinematic models miss.
- Seven of the 26 candidate members of 30–60 Myr groups lie near the dwarf sequence and have field-like Na I. Six of them are Octans candidates. They are probably field stars, but we keep them, because we grouped the stars by published age before measuring them. Without Octans the median is 3.46 Å (16 stars).
- The counts depend on the measured strength. Moving it by its error of ±0.26 Å changes 3 of 173 to between 0 and 13, 7 of 57 to between 4 and 15, 43 of 46 to between 37 and 45, and 5 of 26 to between 0 and 9.
- Lithium alone does not exclude 15 Myr. Of the 46 Lower Centaurus–Crux candidate members, 15 have lithium as weak as the target. Only 3 of them also have Na I as strong. An age above about 20 Myr therefore rests on Na I and on the evolution models.
- The comparison favours low gravity. The field samples have unknown ages and binary fractions, so these counts cannot estimate the odds of an old binary.
- Low metallicity also weakens Na I, but metal-poor dwarfs lie below the sequence, not above it. A flare would have to add a third of the star's light at 8190 Å to dilute a normal line this much.
- The absolute Hα scale depends on the continuum. A Gaussian fit gives 5.9 ± 0.4 Å for the target. For 301 stars in common, the [SDSS activity catalogue](https://data.sdss.org/sas/dr20/vac/mwm/m-dwarf/boss_spectral_activity/) follows 0.34 times our value minus 0.78 Å with a scatter of 0.12 Å. The LineForest values in SkyServer are about 1.25 times ours (170 stars). The target has no value in either.
- Two other choices of the Na I windows gave 8 and 9 weak field stars.

To repeat the measurement, download the "lite" files named in [the table](sdss_lines.csv) with `rsync rsync://dtn.sdss.org/dr20/` and use the table itself as the sample. To repeat the selection as well, save the answers to these two [SkyServer](https://skyserver.sdss.org/dr20/) queries. The random draw depends on the order of the rows, which the server does not guarantee, so a fresh query can return other field stars. The selection needs `banyan_sigma` and `pandas`. The offline check needs neither.

```sql
SELECT sdss_id, gaia_dr3_source_id, ra, dec, l, b, plx, e_plx, pmra, e_pmra, pmde, e_pmde, gaia_v_rad, gaia_e_v_rad,
  g_mag, bp_mag, rp_mag, k_mag, telescope, n_visits, n_good_rvs, min_mjd, max_mjd, v_rad, e_v_rad, std_v_rad,
  xcsao_teff, xcsao_meanrxc, snr, spectral_type, sub_type, rchi2
FROM m_dwarf_type_boss_star
WHERE telescope='lco25m' AND spectral_type IN ('M3.5','M4.0','M4.5') AND plx>6.5 AND e_plx<0.2 AND snr>25 AND g_mag>0

SELECT v.sdss_id, v.mjd, v.fieldid, v.spec_file, v.snr FROM mwm_boss_allvisit v
WHERE v.telescope='lco25m' AND v.sdss_id IN (SELECT sdss_id FROM m_dwarf_type_boss_star
  WHERE telescope='lco25m' AND spectral_type IN ('M3.5','M4.0','M4.5') AND plx>6.5 AND e_plx<0.2 AND snr>25 AND g_mag>0)
```

```bash
python scripts/external/sdss_lines.py select stars.csv visits.csv sequence.csv sample.csv
python scripts/external/sdss_lines.py measure sample.csv spectra/ output/
python scripts/external/fig_spectrum.py local/fig_spectrum.pdf
```

### Velocity

SDSS measures 26.2 ± 3.9 km/s. [M4.0 dwarfs with Gaia DR3 velocities](sdss_rv.csv) show that this telescope reads 4.5 ± 0.3 km/s too high for such stars (355 stars, scatter 3.9 km/s). Other selections by type or colour give 4.1 to 4.8 km/s. The corrected value is 21.7 ± 3.9 km/s. Two small samples closer to this exposure give lower offsets: 3.4 ± 0.9 km/s for 23 mostly warmer stars in the same field and 1.9 ± 0.8 km/s for six similar stars within 30 days. They would raise the corrected velocity by up to 2.6 km/s, which is less than its error. Its mean with Gaia DR4 is 21.3 ± 2.9 km/s. With that velocity the BANYAN Σ field probability is 0.05% for the 2026 models (0.02% without) and 36% for the 2018 models (43% without). Of 3,714 [Gaia DR3 stars](gaia_rv_25deg.csv) within 25° and between 9.5 and 12.5 mas, 407 (11%) have measured velocities within one standard error of the combined velocity (21.299 ± 2.884 km/s before rounding). Neither group prediction enters that count. It describes the local velocity distribution and gives no probability of a chance association match.

### TIC 199547573

The APOGEE survey observed this star on two consecutive nights in June 2019 (SDSS DR17). The velocities are −8.02 and −7.53 km/s at phases 0.23 and 0.61 of the 2.643-day signal. A second reduction gives −10.64 km/s for the first, faint spectrum. SDSS marks that visit as [`RV_SUSPECT`](https://www.sdss.org/dr20/software/pipelines/astra/flags/) because the two methods differ. Both spectra show one set of lines.

The largest difference between any two values is 3.1 km/s. We use it as an illustrative ceiling, not as a limit with a known confidence. If the velocities trace the target, a companion that eclipses it has at most this mass (TIC mass of 0.40 solar masses, times in BJD TDB):

| Eccentricity | At 2.643 d, any orientation | At 5.287 d, dips equally spaced |
|---:|---:|---:|
| 0 | 7 Jupiter masses | 57 |
| 0.05 | 8 | 87 |
| 0.10 | 9 | 193 |
| 0.15 | 11 | no limit |

This disfavours a stellar eclipsing binary on the target with a circular orbit. At twice the period the two visits straddle quadrature, so a small eccentricity can hide a star. A blended neighbour also remains possible.

### Other archives

We found no spectra or images of the three stars in the ESO archive (raw and reduced data within 60 arcsec) and no Hubble or Webb data at MAST (within 30 arcsec). The same queries do return the data of known targets. The main star is not in GALAH DR3 or DR4. The Gemini archive required a login, so we did not search it.

## TIC 199547573 and future TESS sectors

The [Gaia DR4 rows](dr4_199547573.json) for source 1642082309271554688 come from the tables named in the file, queried on 13 December 2026. They give RUWE 1.10, source environment flag 0 and a radial velocity of −7.05 ± 0.98 km/s from 52 visits. The tangential velocity of 157 km/s follows from the proper motion and parallax.

The [epoch velocities](dr4_epochs_199547573.csv) and [those for TIC 375035131](dr4_epochs_375035131.csv) are extracts from the [Gaia DR4 single-lined RVS files](https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/data/) by source ID (regions 231 and 9200, respectively, sector 001). Select the columns in the CSV headers, keeping the identifiers as integers. The [Gaia data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) distinguishes the validity flag from the outliers excluded in the catalogue statistics. Of 54 rows for TIC 199547573, 52 have velocities. The 48 with outlier status zero reproduce the catalogue scatter of 12.68 km/s. Only 45 pass the individual validity flag. Seven measured velocities have bit 9 set for high outlier probability.

For those 45 visits the [offline check](../../scripts/external/check.py) adds 2455197.5 to `obs_time_rv` and converts BJD TCB to BJD TDB. At fixed T₀ = 2459813.5540 and trial periods of 2.643446 and 5.286892 days, we fit γ − K sin(2π(t − T₀)/P) with weights 1/σ². Signed K allows either parity at twice the period. Scaling the covariance by the reduced χ² (2.62 and 2.60 for 43 degrees of freedom) gives −0.07 ± 2.21 and +0.91 ± 2.07 km/s. This circular-orbit diagnostic holds the photometric ephemeris fixed. The validity cut can remove extreme velocities, and blending can suppress the amplitude. We derive no companion mass limit from these fits.

[Sector predictions](tess_point.json) use [tess-point](https://ascl.net/2003.001) 0.9.5.post1, whose pointing table ends at Sector 134. It lists no sector after 98 for TIC 375035131. TIC 199547573 has no data after Sector 85 and returns in Sectors 117–132. [Sector 117](https://tess.mit.edu/tess-year-9-observations/) is scheduled for 10 May to 7 June 2027. Future pointings are provisional.

## Proposed observing runs

The original symmetric screen misses the darker January 13 event because the Sun rises above −18° before the end of a centred five-hour run. The [proposed runs](results.json) use a separate one-minute grid including both UTC endpoints, with the same altitude and darkness limits. Cerro Tololo is represented by 70.8065° W, 30.169° S, 2207 m. The final two columns assume a 2.32 h primary event and round to minutes.

| UTC date in 2027 | Site | Run in UTC | Centre | Weak minus primary | Before ingress | After egress |
|---|---|---|---|---:|---:|---:|
| Jan 13 | Siding Spring | 12:30–17:30 | 15:37 | +265 min | 118 min | 43 min |
| Jan 21 | Siding Spring | 10:48–16:48 | 13:48 | −249 min | 110 min | 110 min |
| Mar 6 | Cerro Tololo | 00:45–05:45 | 03:47 | +555 min | 112 min | 48 min |
| Mar 10 | Cerro Tololo | 00:35–05:35 | 02:52 | +298 min | 68 min | 93 min |

For planning, centre the 3.67 h duration of the [illustrative binary](../fit/alt_models.json) at the Table 4 times. The `long_at_nominal_*` entries give 77/3, 70/70, 72/8 and 27/53 minutes before ingress and after egress, in date order. January 13 risks missing egress. The `binary_*` entries use the free binary fit instead. Its 13-minute advance is sensitive to the fitted ephemeris. Holding the geometry fixed and imposing Table 4 timing [increases χ² by just 1.2](../fit/binary_checks.json). The posterior timing intervals apply only to the non-grazing transit model.

The `weak_offset_min_p2_16_84_98` entries give the 2.5, 16, 84 and 97.5 percentiles of the shift of the 1.261-day clock from its BLS timing. They come from [2,000 resamplings](../secondary/clock.csv) of the 41 sectors, about −11 to +2 minutes (68%) and −27 to +8 minutes (95%) in January, or −28 to +8 minutes in March. The [script](../../scripts/secondary/clock.py) masks the weaker dip at its BLS timing and the primary at its fitted FFI timing, so the range is indicative.

The Moon is below the horizon throughout three runs. January 21 instead offers long baselines on both sides under a bright Moon, useful if the longer binary eclipse is present. March 6 and 10 sample even and odd epochs 482 and 483 relative to Table 4. The fitted FFI epoch used for the alternating-depth test is 101 cycles earlier, so its parity labels are reversed. Equal depths remain compatible with identical eclipses at twice the period.

## Prior catalogue checks

The [MAST index](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) contained the same 134 statistics filenames as the discovery analysis. The target's 25 period and epoch pairs were extracted from the original merged two-minute table. The script checks P, kP, P/k (k from 2 through 5), 3P/2 and 2P/3 to within 1%. It finds no matches for the 3.962-day period or for the 1.261-day period. Entries from overlapping sector runs can repeat the same signal.

[Catalogue counts and response hashes](catalog_counts.json) record the live [TOI](https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv) and [CTOI](https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv) downloads and the [NASA Exoplanet Archive TAP](https://exoplanetarchive.ipac.caltech.edu/TAP/sync) CSV result for `SELECT pl_name,tic_id FROM ps WHERE tic_id='TIC 375035131'`. Compare the ExoFOP TIC ID column exactly. These catalogues change with time. The absence of a match does not establish discovery priority.

**Literature search, 18 December 2026.** We searched arXiv, OpenAlex and Zenodo for `375035131`, `UCAC4 138-008296` and `5477414712199334016`. The only results were version 1.0 of this work and one study of the star’s activity ([Ramsay et al. 2024](https://arxiv.org/abs/2407.07607)). The AAVSO variable star index lists nothing within 0.02° of the star, and the current ExoFOP TOI and CTOI tables do not contain it. Its ExoFOP target page, viewed the same day, lists no candidate and no uploaded file. The same arXiv, OpenAlex and planet-table queries do find TOI-700, and so does the Zenodo query (repeated on 19 December). A SIMBAD query failed and is not counted.

**Search by position, 18 December 2026.** The CDS services (SIMBAD and VizieR in Strasbourg) were offline, so we used the official VizieR mirror at CfA. Each source counts only if a known object was found the same way.

| Source | Result for the star | Control |
|---|---|---|
| VSX (VizieR copy of 18 October 2026), 300″ | Nothing within 278″. The only entry is an RR Lyrae star 4.6′ away | AB Dor found |
| All VizieR catalogues, 10″ | 92 tables. Rotation (0.928–0.930 d), flares and catalogues of SPOC threshold-crossing events ([Osborn et al. 2020](https://doi.org/10.1051/0004-6361/201935345), [Valizadegan et al. 2025](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/170/287)), none of them near 3.962 d or 1.261 d or their simple multiples | TOI-700 found with its planets |
| All VizieR catalogues, 100″ | No eclipsing-binary, transit or planet-candidate table lists any source | The eclipsing binary TIC 167570131, 44′ away, found |
| Gaia DR4 transit, exoplanet, eclipsing-binary and orbit tables, 100″ | Nothing | The nearest entry of each table found |
| ExoFOP TOI and CTOI tables, 10′ | Nothing | TOI-700 and the nearest CTOI found |

SIMBAD, its mirrors, the VSX website and the NASA Exoplanet Archive gave no usable answer by position and are not counted. TIC 375035137 and TIC 375035134 are a catalogued wide pair at about 730 pc and unrelated to the star.

**Repeated on 19 December 2026.** The ExoFOP TOI and CTOI lists (8,183 and 5,139 rows), its target page, the NASA planetary systems table and VSX (100″, VizieR mirror) again list no candidate or variable for the star. arXiv, OpenAlex and Zenodo, searched this time also for `J063835.34-623337.8` (WISEA) and `J06383532-6233382` (2MASS), return only the two works above. NED lists the star as WISEA J063835.34-623337.8 and reports no transit. Each of these services found its control object (TOI-700, AB Dor, M87 or the nearest CTOI). SIMBAD was still offline at CDS, but its CfA mirror answered later that day (control AB Dor). Within 100″ it lists only the star, as the eruptive variable UCAC4 138-008296, and the star UCAC4 138-008291.

Original survey data and the LOPS2 maps retain the source archives' terms and attribution requirements.
