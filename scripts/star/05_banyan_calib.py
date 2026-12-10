"""Calibration of the BANYAN Sigma young-association probability: run both model sets on Gaia DR3 stars at a similar
distance (9.5<plx<12.5 mas) within 25 deg of the target (parallax_over_error>10, RUWE<1.4), no RVs, and record how
often a generic star gets a very low field probability. Most of these stars are old field stars, so the fraction with
P(field)<1e-3 is (approximately) the false-positive rate of the '>99.9 % young' statement for this sky region."""
import io, sys, os, time, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, requests
from astropy.table import Table
import banyan_sigma
from banyan_sigma import membership_probability
OUT = sys.argv[1]; D = os.path.dirname(banyan_sigma.__file__) + '/data/'
f = f'{OUT}/raw/gaia_calib_25deg.csv'
if not os.path.exists(f):
    q = """SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe
    FROM gaiadr3.gaia_source WHERE parallax BETWEEN 9.5 AND 12.5 AND dec < -37.5 AND parallax_over_error>10 AND ruwe<1.4
    AND bp_rp IS NOT NULL"""
    r = requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=900)
    t = pd.read_csv(io.StringIO(r.text))
    from astropy.coordinates import SkyCoord; import astropy.units as u
    sep = SkyCoord(t.ra.values*u.deg, t.dec.values*u.deg).separation(SkyCoord(99.647286*u.deg, -62.560481*u.deg)).deg
    t[sep < 25].to_csv(f, index=False)
s = pd.read_csv(f); print('N stars in 25-deg, 80-105 pc shell', len(s))
# the MOCAdb-2026 model set costs ~160 s per call (7697 hypotheses), so use a random subsample of 2000 stars
s = s.sample(2000, random_state=2026).reset_index(drop=True); print('random subsample', len(s))
df = pd.DataFrame(dict(RA=s.ra, DEC=s.dec, PMRA=s.pmra, PMDEC=s.pmdec, EPMRA=s.pmra_error, EPMDEC=s.pmdec_error, PLX=s.parallax, EPLX=s.parallax_error))
for mname, path in [('MOCAdb2026', D + 'banyan_sigma_parameters.fits'), ('Gagne2018', D + 'as_bsigma_paper/banyan_sigma_parameters.fits')]:
    mod = Table.read(path); t0 = time.time(); pf = []; best = []
    for i in range(0, len(df), 1000):
        o = membership_probability(stars_data=df.iloc[i:i+1000].reset_index(drop=True), use_plx=True, use_rv=False, custom_models=mod.copy())
        pf += list(o['ALL']['FIELD'].values); best += list(np.ravel(o['BEST_HYP'].values))
    s[f'pfield_{mname}'] = pf; s[f'best_{mname}'] = best
    print(mname, f'{time.time()-t0:.0f}s', flush=True)
s.to_csv(f'{OUT}/banyan_calib_25deg.csv', index=False)

for m in ['MOCAdb2026', 'Gagne2018']:
    p = s[f'pfield_{m}']
    print(f'{m}: fraction with P(field) < 1e-3: {(p < 1e-3).mean():.3f}; < 0.01: {(p < 0.01).mean():.3f}; < 0.5: {(p < 0.5).mean():.3f}')
# restrict to stars that sit on/below the main sequence (likely old): M_G within the lower half of the sequence
s['MG'] = s.phot_g_mean_mag + 5*np.log10(s.parallax/100)
import sys as _s; _s.path.insert(0, '.')
eem = pd.read_csv(f'{OUT}/raw/eem_seq.csv') if os.path.exists(f'{OUT}/raw/eem_seq.csv') else None
if eem is not None:
    ms = np.interp(s.bp_rp, eem['Bp-Rp'], eem['M_G']); s['dMG'] = ms - s.MG
    old = (s.dMG < 0.0) & (s.bp_rp > 1.5) & (s.bp_rp < 3.5)
    for m in ['MOCAdb2026', 'Gagne2018']:
        p = s.loc[old, f'pfield_{m}']
        print(f'{m}, M dwarfs on/below the EEM MS (N={old.sum()}): P(field)<1e-3: {(p < 1e-3).mean():.3f}; <0.01: {(p < 0.01).mean():.3f}; <0.5: {(p < 0.5).mean():.3f}')
    for m in ['MOCAdb2026', 'Gagne2018']:
        print(m, 'best-hypothesis counts among P(field)<1e-3:', s.loc[s[f'pfield_{m}'] < 1e-3, f'best_{m}'].value_counts().head(8).to_dict())
s.to_csv(f'{OUT}/banyan_calib_25deg.csv', index=False)
