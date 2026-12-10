"""Gaia DR3 parameters and neighbours for the two weaker candidates (and the main one for reference).
Neighbours: Gaia DR3 within 150" (epoch-2016 positions), TIC v8 within 150" from MAST (Tmag).
A neighbour can host an eclipse of observed depth d only if its flux ratio to the target >= d (100% eclipse):
  dmag_max = -2.5 log10(d)."""
import io, json, numpy as np, pandas as pd, requests
from astroquery.mast import Catalogs
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
OUT = f'{A}/out/search'
S = {199547573: dict(gaia=1642082309271554688, depth=650e-6), 382098683: dict(gaia=4762639241115869568, depth=360e-6),
     375035131: dict(gaia=5477414712199334016, depth=1000e-6)}
def tap(q):
    r = requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=180)
    return pd.read_csv(io.StringIO(r.text))
cols = 'source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,non_single_star,radial_velocity,radial_velocity_error,phot_variable_flag,teff_gspphot'
res = {}
for tic, s in S.items():
    t = tap(f"SELECT {cols} FROM gaiadr3.gaia_source WHERE source_id={s['gaia']}").iloc[0]
    nb = tap(f"SELECT {cols}, DISTANCE(POINT(ra,dec),POINT({t.ra},{t.dec}))*3600 AS sep FROM gaiadr3.gaia_source "
             f"WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({t.ra},{t.dec},{150/3600}))").sort_values('sep')
    nb['dG'] = nb.phot_g_mean_mag-t.phot_g_mean_mag
    nb['pa'] = (np.degrees(np.arctan2((nb.ra-t.ra)*np.cos(np.radians(t.dec)), nb.dec-t.dec)) % 360)
    dmax = -2.5*np.log10(s['depth'])
    cap = nb[(nb.sep > 0.5) & (nb.dG <= dmax)]
    tc = Catalogs.query_region(f"{t.ra} {t.dec}", radius=150/3600, catalog="TIC").to_pandas()
    tc = tc[['ID', 'Tmag', 'Teff', 'rad', 'dstArcSec', 'GAIA', 'disposition']].sort_values('dstArcSec')
    t0 = tc.iloc[0]
    tc['dT'] = tc.Tmag-t0.Tmag
    nb.to_csv(f'{OUT}/gaia_nb_{tic}.csv', index=False); tc.to_csv(f'{OUT}/tic_nb_{tic}.csv', index=False)
    res[tic] = dict(gaia=t.to_dict(), dist_pc_1overplx=1000/t.parallax, dmag_max=dmax,
                    n_gaia_150=int(len(nb)-1), capable_gaia=cap[['source_id', 'sep', 'pa', 'phot_g_mean_mag', 'dG', 'bp_rp', 'parallax', 'ruwe']].round(3).to_dict('records'),
                    tic_within_60=tc[(tc.dstArcSec < 60) & (tc.dstArcSec > 0.5)][['ID', 'Tmag', 'dT', 'dstArcSec', 'disposition']].round(3).to_dict('records'))
    print(f'== TIC {tic}: G={t.phot_g_mean_mag:.3f} BP-RP={t.bp_rp:.3f} plx={t.parallax:.4f}+-{t.parallax_error:.4f} (d~{1000/t.parallax:.1f} pc) '
          f'RUWE={t.ruwe:.3f} ipd_frac_multi_peak={t.ipd_frac_multi_peak} ipd_gof_harm_amp={t.ipd_gof_harmonic_amplitude:.4f} NSS={t.non_single_star} '
          f'RV={t.radial_velocity}+-{t.radial_velocity_error} var={t.phot_variable_flag}')
    print(f'   Gaia sources within 150": {len(nb)-1}; able to produce depth {s["depth"]*1e6:.0f} ppm (dG<={dmax:.2f}): {len(cap)}')
    print(cap[['source_id', 'sep', 'pa', 'phot_g_mean_mag', 'dG', 'bp_rp', 'parallax', 'ruwe']].round(2).to_string())
    print('   TIC within 60":'); print(tc[tc.dstArcSec < 60].round(3).to_string())
json.dump(res, open(f'{OUT}/stars_nb.json', 'w'), indent=1, default=str)
