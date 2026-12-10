"""Query Gaia DR3 (ESA TAP) for TIC 375035131: astrometry/photometry, quality flags, astrophysical
parameters, 2MASS + AllWISE crossmatch, and all Gaia sources within 5" and 60"."""
import io, json, sys, requests, pandas as pd, numpy as np
OUT = sys.argv[1]
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
SID = 5477414712199334016
def q(adql, name):
    r = requests.post(TAP, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql), timeout=300)
    r.raise_for_status()
    t = pd.read_csv(io.StringIO(r.text)); t.to_csv(f'{OUT}/{name}.csv', index=False); return t
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 200)
g = q(f"""SELECT source_id, ref_epoch, ra, ra_error, dec, dec_error, parallax, parallax_error, parallax_over_error,
 pmra, pmra_error, pmdec, pmdec_error, ruwe, astrometric_excess_noise, astrometric_excess_noise_sig,
 astrometric_params_solved, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win,
 phot_g_mean_mag, phot_g_mean_flux_over_error, phot_bp_mean_mag, phot_bp_mean_flux_over_error,
 phot_rp_mean_mag, phot_rp_mean_flux_over_error, bp_rp, phot_bp_rp_excess_factor, phot_bp_n_blended_transits,
 phot_rp_n_blended_transits, phot_variable_flag, radial_velocity, radial_velocity_error, rv_nb_transits,
 non_single_star, duplicated_source, visibility_periods_used, l, b, teff_gspphot, logg_gspphot, mh_gspphot,
 distance_gspphot, ag_gspphot, classprob_dsc_combmod_star
 FROM gaiadr3.gaia_source WHERE source_id={SID}""", 'gaia_target')
print(g.T.to_string())
# corrected BP-RP excess factor C* (Riello et al. 2021, eq. 6 & table 2)
x = g.bp_rp[0]; C = g.phot_bp_rp_excess_factor[0]
f = 1.162004 + 0.011464*x + 0.049255*x**2 - 0.005879*x**3 if 0.5 <= x < 4 else None
sig = 0.0059898 + 8.817481e-12*g.phot_g_mean_mag[0]**7.618399
print('C* =', C - f, ' sigma_C*(G) =', sig, ' C*/sigma =', (C-f)/sig)
ap = q(f"SELECT * FROM gaiadr3.astrophysical_parameters WHERE source_id={SID}", 'gaia_ap')
cols = [c for c in ap.columns if any(k in c for k in ['teff_gspphot','logg_gspphot','mh_gspphot','radius','lum_flame','mass_flame','age_flame','teff_msc','teff_espucd','spectraltype','activityindex','classprob','flags_gspphot','ew_espels_halpha','radius_flame','evolstage'])]
print(ap[cols].T.to_string())
# 2MASS
tm = q(f"""SELECT b.source_id, b.original_ext_source_id, b.angular_distance, b.number_of_neighbours, b.number_of_mates,
 t.designation, t.ra, t.dec, t.j_m, t.j_msigcom, t.h_m, t.h_msigcom, t.ks_m, t.ks_msigcom, t.ph_qual
 FROM gaiadr3.tmass_psc_xsc_best_neighbour AS b JOIN gaiadr3.tmass_psc_xsc_join AS j ON b.original_ext_source_id=j.original_psc_source_id
 JOIN gaiadr1.tmass_original_valid AS t ON j.original_psc_source_id=t.designation WHERE b.source_id={SID}""", 'gaia_2mass')
print(tm.T.to_string())
wi = q(f"""SELECT b.source_id, b.original_ext_source_id, b.angular_distance, w.designation, w.w1mpro, w.w1mpro_error,
 w.w2mpro, w.w2mpro_error, w.w3mpro, w.w3mpro_error, w.w4mpro, w.w4mpro_error, w.cc_flags, w.ph_qual
 FROM gaiadr3.allwise_best_neighbour AS b JOIN gaiadr1.allwise_original_valid AS w ON b.original_ext_source_id=w.designation
 WHERE b.source_id={SID}""", 'gaia_allwise')
print(wi.T.to_string())
ra, dec = g.ra[0], g.dec[0]
nb = q(f"""SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag,
 bp_rp, ruwe, astrometric_params_solved, DISTANCE(POINT({ra},{dec}),POINT(ra,dec))*3600 AS sep_arcsec,
 DEGREES(ATAN2(SIN(RADIANS(ra-{ra}))*COS(RADIANS(dec)), COS(RADIANS({dec}))*SIN(RADIANS(dec))-SIN(RADIANS({dec}))*COS(RADIANS(dec))*COS(RADIANS(ra-{ra})))) AS pa_deg
 FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{60/3600})) ORDER BY sep_arcsec""", 'gaia_within60')
nb['pa_deg'] = nb.pa_deg % 360
print(nb.to_string(index=False))
print('N within 5":', (nb.sep_arcsec < 5).sum() - 1)
# Gaia DR3 sources with similar proper motion/parallax within 1 deg (wide comoving companions)
pmra, pmdec, plx = g.pmra[0], g.pmdec[0], g.parallax[0]
cm = q(f"""SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, radial_velocity,
 DISTANCE(POINT({ra},{dec}),POINT(ra,dec))*3600 AS sep_arcsec FROM gaiadr3.gaia_source
 WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},1.0)) AND parallax BETWEEN {plx-1.5} AND {plx+1.5}
 AND ABS(pmra-({pmra}))<5 AND ABS(pmdec-({pmdec}))<5 ORDER BY sep_arcsec""", 'gaia_comoving_1deg')
print('Comoving candidates within 1 deg (|dpm|<5 mas/yr, |dplx|<1.5 mas):'); print(cm.to_string(index=False))
