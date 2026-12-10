# Gaia DR3 sources within 180" of TIC 375035131; adds TESS magnitude from Gaia photometry (Stassun et al. 2019, AJ 158, 138, eq. 1)
import io,sys,numpy as np,pandas as pd,requests
ra,dec=99.64729,-62.56048
q=f"""SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,phot_g_mean_mag AS g,phot_bp_mean_mag AS bp,phot_rp_mean_mag AS rp,ruwe
FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{180/3600}))"""
r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=300)
G=pd.read_csv(io.StringIO(r.text))
G['sep']=np.hypot((G.ra-ra)*np.cos(np.radians(dec)),G.dec-dec)*3600
G['pa']=np.degrees(np.arctan2((G.ra-ra)*np.cos(np.radians(dec)),G.dec-dec))%360
c=G.bp-G.rp
T=G.g-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473   # Stassun+2019 eq.1 (valid -0.2<BP-RP<3.0)
T=np.where((c>-0.2)&(c<3.0),T,np.where(np.isfinite(G.rp),G.rp-0.1,G.g-0.43))  # fallbacks (approximate)
G['tmag']=T
G=G.sort_values('sep').reset_index(drop=True)
G.to_csv(sys.argv[1],index=False)
print(len(G)); print(G.head(15).to_string())
