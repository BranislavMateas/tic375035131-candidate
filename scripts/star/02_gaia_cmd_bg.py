"""Random ~10% subset of Gaia DR3 stars within 100 pc for the CMD background
(parallax>10 mas, parallax_over_error>10, RUWE<1.4, BP and RP present). Uses random_index (a random permutation of
the full catalogue), so random_index < 1.8e8 selects ~10% of sources at random."""
import io, sys, requests, pandas as pd
OUT = sys.argv[1]
adql = """SELECT source_id, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, phot_bp_rp_excess_factor
FROM gaiadr3.gaia_source WHERE parallax > 10 AND parallax_over_error > 10 AND ruwe < 1.4
AND bp_rp IS NOT NULL AND random_index < 180000000"""
r = requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql), timeout=900)
r.raise_for_status(); t = pd.read_csv(io.StringIO(r.text)); t.to_csv(f'{OUT}/gaia_100pc_random10pct.csv.gz', index=False)
print(len(t))
