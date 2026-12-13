# Independent observations and catalogue checks for TIC 375035131

Archive checks dated 12 December 2026 include a 13 December supplement for Gaia and observing windows. Run the following from the repository root with Python, NumPy, Astropy and astropy-healpix. The calculation works offline. The reference environment used Python 3.13.5, NumPy 2.5.5, Astropy 8.0.3, astropy-healpix 2.0.1 and astropy-iers-data 0.2026.12.7.0.34.41. Earth orientation predictions may change slightly between versions.

```bash
python scripts/external/check.py > local-results.json
diff -u data/external/results.json local-results.json
```

[The results](results.json) use the Table 4 circular, non-grazing ephemeris and [10,360 paired posterior draws](../fit/post_2min_pw_bw03_all_null_ng.npz). The calculations below do not change the TESS fits.

## Gaia

[Additional DR4 fields](dr4_environment.json) were retrieved on 13 December for source 5477414712199334016. Query the indicated Gaia tables with the same source ID below. The [flag definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html) indicates consistency with a single point source for flag 0. The [source environment analysis](https://arxiv.org/abs/2612.03779) describes detection limits. The 61 matched astrometric transits and RUWE 1.004 give context for that classification. Detection completeness varies with separation and contrast. The [low-mass star catalogue](https://arxiv.org/abs/2612.03434) lists CPL8 as the best hypothesis with a score of 0.99976. We read that score as the total probability of belonging to any young association, because it equals one minus the field probability. The catalogue text calls it the probability of the most probable group. Our [replay of the 2026 BANYAN Σ models](banyan_dr4.json) on the DR4 astrometry gives 0.99976 for all young associations together and 60.5% for CPL8 itself. The catalogue data overlap the evidence used for the DR3 membership analysis and supply no independent age.

The injection tests in the source environment analysis give the contrast at which half of the companions are recovered. [Our values](gaia_sensitivity.csv) for primaries of G = 13.5–15.5 are digitised from the pixels of Figure 2, using the axis ticks for calibration and the colours of the three curves. They range from 3.9 to 4.6 mag between 0.4 and 1.45 arcsec and fall to 3.2 mag at 0.25 arcsec. Reading errors are about 0.1 mag beyond 0.25 arcsec and larger inside. These averages are not a contrast curve for this star.

Query [ESA TAP](https://gea.esac.esa.int/tap-server/tap/sync) with the following template. The CSV names are the table names. Keep the 64-bit identifier as a string or integer throughout.

```sql
SELECT * FROM gaiadr4.gaia_source WHERE source_id = 5477414712199334016
```

Repeat for `all_source_rvs`, `all_source_flags`, `vari_classifier_result`, `vari_rotation_modulation`, `gaia_exoplanet_candidates` and `vari_planetary_transit`. The latter two returned headers only. Propagating the [DR3 position](../pix/gaia_dr3_180as.csv) with its proper motion to J2017.5 gives a 0.19 mas separation from the DR4 position. DR4 RUWE is 1.004. The SOLARLIKE label is a variability class. The classifier marks this source as used in training and there are zero valid rotation segments. We infer no new rotation period or age from this label.

The [DR4 RVS table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html) contains a valid single-star combined RV of 20.788 ± 4.236 km/s from 31 RVS visits. The two tables report the same measurement. The outlier score is 0.45, a classifier output with no assumed probability calibration. There is no systemic RV solution. Individual velocities are very noisy (catalogue robust scatter about 99 km/s). We do not infer orbital variability, a companion mass or association membership from them. [Comparison stars](dr4_rv_scatter.csv) with similar properties show that such scatter is common: 369 of 3,946 (9%) have a robust scatter of at least 99.2 km/s. The query below returned all stars that meet its conditions on 13 December 2026, including the target.

```sql
SELECT source_id, rv_std_dev_robust FROM gaiadr4.all_source_rvs
WHERE grvs_mag BETWEEN 12.75 AND 13.05 AND rv_template_teff = 3700 AND rv_template_logg >= 4.5
  AND rv_nb_transits BETWEEN 24 AND 40 AND radial_velocity_single IS NOT NULL
```

Differences relative to the two astrometry-only BANYAN predictions divide the absolute residual by the quadrature sum of the quoted errors. This comparison assumes independent errors and ignores non-Gaussian outliers. The velocity did not enter our BANYAN calculations. The source has an epoch photometry flag, but ESA DataLink returned a database error and the AIP mirror was under maintenance during the checks. No Gaia epoch photometry entered the transit analysis.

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

## TIC 199547573 and future TESS sectors

The [Gaia DR4 rows](dr4_199547573.json) for source 1642082309271554688 come from the tables named in the file, queried on 13 December 2026. They give RUWE 1.10, source environment flag 0 and a radial velocity of −7.05 ± 0.98 km/s from 52 visits. The tangential velocity of 157 km/s follows from the proper motion and parallax.

[Sector predictions](tess_point.json) use [tess-point](https://ascl.net/2003.001) 0.9.5.post1, whose pointing table ends at Sector 134. It lists no sector after 98 for TIC 375035131. TIC 199547573 has no data after Sector 85 and returns in Sectors 117–132. [Sector 117](https://tess.mit.edu/tess-year-9-observations/) is scheduled for 10 May to 7 June 2027. Future pointings are provisional.

## Proposed observing runs

The original symmetric screen misses the darker January 13 event because the Sun rises above −18° before the end of a centred five-hour run. The [proposed runs](results.json) use a separate one-minute grid including both UTC endpoints, with the same altitude and darkness limits. Cerro Tololo is represented by 70.8065° W, 30.169° S, 2207 m. The final two columns assume a 2.32 h primary event and round to minutes.

| UTC date in 2027 | Site | Run in UTC | Centre | Weak minus primary | Before ingress | After egress |
|---|---|---|---|---:|---:|---:|
| Jan 13 | Siding Spring | 12:30–17:30 | 15:37 | +265 min | 118 min | 43 min |
| Jan 21 | Siding Spring | 10:48–16:48 | 13:48 | −249 min | 110 min | 110 min |
| Mar 6 | Cerro Tololo | 00:45–05:45 | 03:47 | +555 min | 112 min | 48 min |
| Mar 10 | Cerro Tololo | 00:35–05:35 | 02:52 | +298 min | 68 min | 93 min |

The [illustrative equal-binary fit](../fit/alt_models.json) predicts a 3.67 h eclipse every half orbit with its own fitted period and epoch. The `binary_*` entries give its nominal UTC centre and baseline lengths, without a timing uncertainty estimate. In date order the minutes before ingress and after egress are 64/16, 57/83, 59/21 and 14/66. The posterior timing offsets apply only to the non-grazing transit model.

The `weak_offset_min_p2_16_84_98` entries give the 2.5, 16, 84 and 97.5 percentiles of the shift of the 1.261-day clock from its BLS timing. They come from [2,000 resamplings](../secondary/clock.csv) of the 41 sectors, about −11 to +2 minutes (68%) and −28 to +8 minutes (95%). The [script](../../scripts/secondary/clock.py) detrends with a mask centred on the BLS timing, so the range is indicative.

The Moon is below the horizon throughout three runs. January 21 instead offers long baselines on both sides under a bright Moon, useful if the longer binary eclipse is present. March 6 and 10 sample even and odd epochs 482 and 483 relative to Table 4. The fitted FFI epoch used for the alternating-depth test is 101 cycles earlier, so its parity labels are reversed. Equal depths remain compatible with identical eclipses at twice the period.

## Prior catalogue checks

The [MAST index](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html) contained the same 134 statistics filenames as the discovery analysis. The target's 25 period and epoch pairs were extracted from the original merged two-minute table. The script checks P, kP, P/k (k from 2 through 5), 3P/2 and 2P/3 to within 1%. It finds no matches for the 3.962-day period or for the 1.261-day period. Entries from overlapping sector runs can repeat the same signal.

[Catalogue counts and response hashes](catalog_counts.json) record the live [TOI](https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv) and [CTOI](https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv) downloads and the [NASA Exoplanet Archive TAP](https://exoplanetarchive.ipac.caltech.edu/TAP/sync) CSV result for `SELECT pl_name,tic_id FROM ps WHERE tic_id='TIC 375035131'`. Compare the ExoFOP TIC ID column exactly. These catalogues change with time. The absence of a match does not establish discovery priority.

Original survey data and the LOPS2 maps retain the source archives' terms and attribution requirements.
