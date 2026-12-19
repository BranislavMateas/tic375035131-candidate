# TIC 375035131 | analysis fixed before measuring the dip

Only the brief, team instructions and FITS metadata have been read. The brief
gave ~3.96 d and ~0.1%, and rules.md disclosed a possible 7.924 d binary.
This is a conditional remeasurement, not blind discovery. Do not open the
paper or archived analyses until results.json exists. Freeze all choices
before comparison. Use seed 375035131, single-thread numerical libraries.

## Data and controls

* Read finite TIME (BTJD) and PDCSAP_FLUX for this TIC at QUALITY=0.
  Normalize by sector median into ppm. Estimate sector white noise by MAD
  of successive two-minute differences divided by sqrt(2), with Gaussian
  calibration. Reject only gross excursions beyond seven times the larger
  of this and the robust sector scatter from the median. No gap filling.
* Locate the signal in sectors through 69 by stacking local joint linear
  baseline + 90-minute box scores near 3.962 d (±0.006 d, ±4 h windows).
  Refine the discovery ephemeris with a smooth compact dip template.
  Freeze this discovery timing for the significance test. All 87–98
  tests are retrospective.
* Select local polynomial degree 1–4 and half-window 3, 4, 5 or 6 h
  **only** by off-event controls. Use the same control centres for all
  choices, shifted 0.4 to P−0.4 d. Minimize the RMS of stacked
  90-minute depth estimates across shifts, including bias. Exclude windows
  without adequate coverage (at least half the box and 30 min each side).
  Use one baseline per event and sector. Project it out of both data and
  model by least squares. No interpolation or sequential transit filtering.
* Calibrate the white uncertainties using the RMS of control ephemeris
  box depths in formal sigma units, floored at one. Use the same recipe
  for all sectors and 87–98 separately. Use the all-sector scale for
  shape and comparisons. Score the actual fixed 90-minute box by this
  empirical scale. Also report the rank against at least 500 random control
  ephemerides with offsets drawn independently at the first and last time
  in [0.4,P−0.4] d, interpolated linearly. Controls overlap. No tail
  extrapolation or global false alarm probability.
* Compute a stellar rotation null with local polynomials plus sin/cos at
  0.928 d and its first two higher harmonics per season, fitted jointly
  in the same windows. Project these common nuisance terms out for all
  shape fits, including binaries, using identical errors and samples.

## Shape and inference

* Integrate radial stellar rings occulted by an opaque disk, with quadratic
  limb darkening and two-minute exposure averaging. Check a uniform disk
  against exact circle overlap and compare a limb-darkened case to adaptive
  quadrature. Inject P from discovery, k=0.035, b=0.45, density 6 g/cm³,
  u=(0.145,0.486) at +0.43 cycles into the actual data. Refit and check
  the shape, timing and depth. Do not change the method based on recovery.
* Gaussian likelihood with common scaled errors. Fit circular orbits using
  the exact separation and contact duration. Report instantaneous mid-depth,
  circular density, P, centre time, k, b and T14. Translate epoch to the
  integer transit nearest minimum P–time covariance. Use the supplied
  independent Gaussian radius only for a conditional radius conversion.
* Priors conditional on the peak, uniform within ±30 minutes in epoch near
  mid-series and ±6 s in P about discovery. Independent physical quadratic
  coefficients, Gaussians with widths 0.1 and means above, truncated to
  monotonic nonnegative intensity. Log-uniform k in [0.005,0.5], uniform
  b in [0,1+k]. Split by b<1−k and its complement, then recombine with
  their prior masses. Compare log-uniform density 0.1–100 g/cm³ with
  uniform over the same limits. Allow the data to constrain duration.
  Binary at twice P has two identical stars, b uniform [0,2], same density
  prior per star with both masses in Kepler's law. Total binary flux
  fraction uniform [0,1], half contributed by the eclipsed star.
* Use numerical minimization and posterior sampling/integration with the
  stated prior measure. Check both branches and density sensitivity.
  Report evidence only if independent integration checks support it.
  Absolute chi-square uses fitted residuals with baseline terms removed.
  Compare chi-square even when prior-dependent evidence is unreliable.

## Other checks

* At the fitted timing use the same local box estimator in four bins of
  fixed 0.928 d phase and also relative to maximum of the out-of-event
  fundamental fitted in each sector. Compare sectors split at median
  fundamental semi-amplitude. Repeat at shifts ±1 to ±10 rotation periods,
  rejecting offsets within the half-window plus 2 h of another predicted
  centre. A stable spot pattern should recur at the same rotation phase.
* Report season timing and depth using fixed best non-grazing shape with
  free shift (±40 min) and amplitude. Use profile Δχ²=1 and scaled errors.
  Also measure odd minus even and phase 0.5 with the fixed box. Count
  observed events separately from those admitted to the fit.
* Compare archived numbers only after saving results. Shared photons and
  priors preclude an independent detection. Document differences, limitations
  and a decisive follow-up in REPORT.md.

## Supplemental diagnostic before comparison

The planned fits put the period close to the +6 s prior edge. Preserve those
results. Also repeat all three integrations with twice the timing ranges
(±60 min and ±12 s), with the same samples, baselines, noise and other priors.
This extension was decided after seeing the initial fit. Do not select the
better-looking result. Use the original fit for the planned split tests.
Record additional size-prior sensitivity by reweighting to uniform k and a
log-uniform binary fraction from 0.0001 to 1.
