# Additional TESS signals in v2.1

The [offline calculation](../../scripts/secondary/check.py) reads the archived sector depths, comparison windows, centroid fits and model probabilities. Run from the repository root with the [main dependencies](../../requirements.txt).

```bash
mkdir -p local
python scripts/secondary/check.py > local/secondary.json
cmp local/secondary.json data/secondary/results.json
```

## TIC 375035131 at 1.261 days

[Sector estimates](sectors.csv) are in ppm. The [original second BLS peak](../search/tic375035131_peaks.json) fixes the clock and a box of width 0.8 times the 1.49472 h search duration. Columns ending in `_white` give formal errors used for inverse-variance weighting. The [later-sector unmasked test](../oos/SUMMARY.md) uses a separate procedure.

- **Masked series.** Remove rotation and use a 0.3 d biweight on 41 SPOC two-minute light curves. Mask the main events using the fitted FFI timing, and protect the 1.261 d signal within 0.75 times its duration plus 15 minutes on either side. Discard main-event windows before measuring. For each [comparison phase](control_depths.csv), protect the trial box in the same way and refit the trend. The full-series and later-sector scores use the mean and population standard deviation of these 160 depths. Trial centres are 8.68 minutes apart for 71.75-minute boxes. The scores describe this particular grid and cannot be extrapolated to Gaussian tails.
- **Shared sectors.** Apply the same final 0.5 d biweight without pre-whitening to SPOC and QLP. Mask both signals within 0.75 times their respective duration plus 12 minutes, and exclude main windows. Here the primary clock uses 3.9620626 d, BTJD 2560.94480 and a 2.27 h duration. Blank columns denote the two sectors lacking a QLP counterpart. The [summary](results.json) includes the range of paired differences after omitting one sector at a time. The products share observations and differ in upstream extraction and sampling.

To regenerate [the sector estimates](../../scripts/secondary/photometry.py), set `TIC_RAW` as in the repository README and cache the 39 QLP FITS files as `local/qlp/qlp_sNNNN.fits`. The [QLP helper](../../scripts/qlp/qlp375.py) uses the public TESS archive. Append `--controls` to the last command to refit all 160 control phases. This can take hours. Allow floating-point roundoff when comparing depths.

```bash
mkdir -p local/qlp
python scripts/qlp/qlp375.py local/qlp
python scripts/secondary/photometry.py local/qlp local/replay
```

## Source tests

The [centroid script](../../scripts/pix/centroid.py) uses the method in the [pixel notes](../pix/SUMMARY.md) with the relevant signal timing. For the shorter period we discard ±0.075 d around the primary. For TIC 199547573 we use 2.643446 d, BTJD 2813.55397 and 1.486 h. Each fit uses its own measured local depth. See the [short-period hypotheses](prf375.csv) and [TIC 199547573 hypotheses](prf199.csv). The relative chi-squared values compare source positions with the same sector coverage. They do not measure posterior odds. The feasibility flag tests the median required eclipse fraction against unity.

Rebuild using the original SPOC files and a separate Python 3.12 environment with tess-prf 0.1.3, Astropy 6.1.7, NumPy 1.26.4, pandas 3.0.6, SciPy 1.17.1 and wotan 2.1.1. Set `TIC_PIX_OUT` to a working directory containing the [TESS PRF calibrations](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) under `prf/start_s0001` and `prf/start_s0004`. Run `python scripts/pix/centroid.py --signal short` and `python scripts/pix/centroid.py --signal 199`. The archived [southern](../pix/gaia_dr3_180as.csv) and [northern](field/gaia199.csv) scenes use Gaia DR3 sources within 180 arcsec.

## TIC 199547573 at 2.643 days

The [field model](../../scripts/secondary/field.py) uses TRICERATOPS 1.1.0, with cached inputs substituted for its catalogue and cutout downloads. It uses a different aperture approximation from the centroid analysis. No centroid likelihood enters the model.

- [Stellar catalogue](field/scene.json) from MAST on 13 December 2026. A TIC cone query centred on 240.721076256601°, 65.7837559493944° with radius 202.5 arcsec returned 52 rows. The [TIC disposition rule](https://arxiv.org/abs/2108.04778) removes duplicate TIC 1201274036 and keeps TIC 199547576 and TIC 1201274035. The same row mask applies to projected coordinates. The [field-star sample](field/199547573_gaia_background.csv) is the fixed Gaia background supplied by TRICERATOPS.
- [Folded photometry and apertures](field/photometry.npz) from [24 SPOC files](field/fits.sha256). We propagate J2000 positions using linear proper motions (zero when missing), project through each aperture WCS, and use the pipeline optimal pixels. We assume a depth of 700 ppm for dilution. The 72 ten-minute bins share the median standard error of 216 ppm. The model treats them as independent.
- [Robo-AO contrast curve](field/robo.csv) from [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=199547573), files 40396 and 46400, [Lamman et al. 2020](https://doi.org/10.3847/1538-3881/ab6ef1). The columns give separation in arcseconds and contrast in magnitudes. We apply the i′ curve in the TESS band without colour conversion. This approximation affects unresolved blends.

The seed tables [1](field/motion_1.csv), [2](field/motion_2.csv) and [3](field/motion_3.csv) each use one million draws per scenario. FPP is one minus the summed TP, PTP and DTP probabilities. NFPP sums the probabilities on all other TIC IDs. We average (FPP − NFPP)/(1 − NFPP) separately over runs to illustrate the effect of excluding all neighbours. This hypothetical exclusion requires additional evidence. The two reported neighbours' share is their mean combined probability divided by mean NFPP.

Replay the model offline in a separate Python 3.12 environment. The optional rebuild reads `TIC_RAW` and verifies the 24 FITS hashes. Use the main Python 3.13 environment for that step.

```bash
python scripts/secondary/field.py local/replay --rebuild
python3.12 -m venv local/tri
local/tri/bin/python -m pip install -r scripts/secondary/requirements-triceratops.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
local/tri/bin/python scripts/secondary/field.py local/replay --seeds 1 2 3
```

The last command always uses the archived photometry unless `--rebuild` is also supplied. The external catalogues, images and survey products retain their original terms.
