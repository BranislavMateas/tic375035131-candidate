"""TIC v8.2 catalogue row for the target (MAST Catalogs.query_criteria) + neighbours within 60"."""
import sys, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Catalogs
import pandas as pd
OUT = sys.argv[1]
t = Catalogs.query_criteria(catalog='Tic', ID=375035131).to_pandas()
t.to_csv(f'{OUT}/tic_target.csv', index=False)
cols = ['ID','version','ra','dec','Tmag','e_Tmag','Teff','e_Teff','logg','e_logg','rad','e_rad','mass','e_mass','rho','e_rho',
        'lum','e_lum','d','e_d','plx','e_plx','contratio','numcont','Jmag','e_Jmag','Hmag','e_Hmag','Kmag','e_Kmag','GAIA','TWOMASS',
        'ALLWISE','spectype','lumclass','TeffFlag','splists','disposition','ebv','e_ebv','prox','MH','e_MH','objType','typeSrc']
print(t[[c for c in cols if c in t.columns]].T.to_string())
n = Catalogs.query_region('99.647286 -62.560481', radius=60/3600, catalog='Tic').to_pandas()
n[['ID','Tmag','dstArcSec','GAIA','Teff','plx','disposition']].to_csv(f'{OUT}/tic_within60.csv', index=False)
print(n[['ID','Tmag','dstArcSec','GAIA','Teff','plx','disposition','duplicate_id']].to_string(index=False))
