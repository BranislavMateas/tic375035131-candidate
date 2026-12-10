"""Heliocentric UVW of TIC 375035131 for a grid of assumed RVs (U toward the Galactic centre, V toward rotation,
W toward the NGP; not corrected to the LSR), and BANYAN Sigma membership as a function of the assumed RV (both model
sets; assumed RV uncertainty 1 km/s). Also lists the UVW centres of the relevant BANYAN 2018 / MOCAdb 2026 models."""
import sys, os, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord, Galactic
from astropy.table import Table
import banyan_sigma
from banyan_sigma import membership_probability
OUT = sys.argv[1]; D = os.path.dirname(banyan_sigma.__file__) + '/data/'
g = pd.read_csv(f'{OUT}/raw/gaia_target.csv').iloc[0]
rvs = np.array([10, 14, 16, 18, 19, 20, 21, 22, 23, 24, 25, 26, 28, 32.])
rows = []
for rv in rvs:
    c = SkyCoord(ra=g.ra*u.deg, dec=g.dec*u.deg, distance=(1000/g.parallax)*u.pc, pm_ra_cosdec=g.pmra*u.mas/u.yr,
                 pm_dec=g.pmdec*u.mas/u.yr, radial_velocity=rv*u.km/u.s).galactic
    v = c.velocity.d_xyz.to(u.km/u.s).value; x = c.cartesian.xyz.to(u.pc).value
    rows.append(dict(RV=rv, U=v[0], V=v[1], W=v[2]))
uvw = pd.DataFrame(rows); print('XYZ (pc):', np.round(x, 2)); print(uvw.round(2).to_string(index=False))
# MC uncertainty of UVW at RV=22 (astrometric errors only)
df = pd.DataFrame(dict(RA=[g.ra]*len(rvs), DEC=[g.dec]*len(rvs), PMRA=[g.pmra]*len(rvs), PMDEC=[g.pmdec]*len(rvs),
                       EPMRA=[g.pmra_error]*len(rvs), EPMDEC=[g.pmdec_error]*len(rvs), PLX=[g.parallax]*len(rvs),
                       EPLX=[g.parallax_error]*len(rvs), RV=rvs, ERV=[1.0]*len(rvs)))
for mname, path in [('Gagne2018', D + 'as_bsigma_paper/banyan_sigma_parameters.fits'), ('MOCAdb2026', D + 'banyan_sigma_parameters.fits')]:
    mod = Table.read(path)
    o = membership_probability(stars_data=df, use_plx=True, use_rv=True, custom_models=mod.copy())
    allp = o['ALL']; cols = [c for c in allp.columns]
    res = pd.DataFrame({'RV': rvs, 'P_field': allp['FIELD'].values, 'best': np.ravel(o['BEST_HYP'].values)})
    top = allp.drop(columns=['FIELD']).max(axis=0).sort_values(ascending=False).index[:6]
    for h in top: res[h] = allp[h].values
    print(f'\n=== {mname}: membership vs assumed RV (+-1 km/s)'); print(res.round(4).to_string(index=False))
    res.to_csv(f'{OUT}/banyan_rvgrid_{mname}.csv', index=False)
    # model centres (UVW) for relevant hypotheses
    names = np.array([n.strip() for n in mod['NAME']])
    for h in ['CAR', 'COL', 'THA', 'CARN', 'CPL8', 'FCCN', 'GRSCOS2', 'AUSC', 'FORH']:
        k = np.where(names == h)[0]
        if len(k) == 0: continue
        cv = np.array(mod['CENTER_VEC'][k]); w = np.array(mod['COEFFICIENT'][k]) if 'COEFFICIENT' in mod.colnames else None
        cvm = cv.mean(axis=0) if cv.ndim == 2 else cv
        print(f'  {mname} {h}: n_components={len(k)}, mean centre XYZ=({cvm[0]:.1f},{cvm[1]:.1f},{cvm[2]:.1f}) pc, UVW=({cvm[3]:.2f},{cvm[4]:.2f},{cvm[5]:.2f}) km/s')
