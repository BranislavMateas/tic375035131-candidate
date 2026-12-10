"""Stellar parameters of TIC 375035131 for a young star.
- M_G, M_Ks from Gaia DR3 parallax (no extinction: d=91.6 pc, inside the Local Bubble; TIC E(B-V)=0).
- Height above the main sequence at the target's BP-RP: (i) Mamajek's dwarf sequence (EEM table v2022.04.16,
  Pecaut & Mamajek 2013) and (ii) the median of the 100-pc Gaia DR3 random sample in a narrow colour bin.
- Teff from BP-RP via the same EEM dwarf table (adopted uncertainty +-150 K to include colour-Teff scale differences
  between dwarfs and pre-main-sequence stars), cross-checked with TIC v8 and Gaia DR3 MSC/GSP-Phot.
- L_bol from Ks (and J) with BC_K = BC_V + (V-Ks) and BC_J = BC_V + (V-J) from the EEM table, interpolated in BP-RP.
- R from Stefan-Boltzmann; mass and age from BHAC15 tracks interpolated in (Teff, L) and from BHAC15 Gaia isochrones
  in (BP-RP, M_G); single star and equal-mass binary (each component L/2, M_G+0.753).
- rho_star for TIC main-sequence values and for the young-star solution (Monte Carlo)."""
import sys, numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator, interp1d
sys.path.insert(0, '.'); from bhac15 import read_iso, read_tracks
OUT = sys.argv[1]; rng = np.random.default_rng(42); N = 200000
g = pd.read_csv(f'{OUT}/raw/gaia_target.csv').iloc[0]; tm = pd.read_csv(f'{OUT}/raw/gaia_2mass.csv').iloc[0]
tic = pd.read_csv(f'{OUT}/raw/tic_target.csv').iloc[0]
plx, eplx = g.parallax, g.parallax_error
dmod = 5*np.log10(1000/plx) - 5; edmod = 5/np.log(10)*eplx/plx
MG = g.phot_g_mean_mag - dmod; MK = tm.ks_m - dmod; MJ = tm.j_m - dmod
eBP = 1.0857/g.phot_bp_mean_flux_over_error; eRP = 1.0857/g.phot_rp_mean_flux_over_error; eG = 1.0857/g.phot_g_mean_flux_over_error
ebprp = np.hypot(eBP, eRP); bprp = g.bp_rp
print(f'd = {1000/plx:.2f} +- {1000*eplx/plx**2:.2f} pc; dist. modulus {dmod:.4f} +- {edmod:.4f}')
print(f'M_G = {MG:.3f} +- {np.hypot(edmod, eG):.3f}; BP-RP = {bprp:.3f} +- {ebprp:.3f} (formal, flux errors only); M_Ks = {MK:.3f} +- {np.hypot(edmod, tm.ks_msigcom):.3f}; M_J = {MJ:.3f}')
# ---- EEM table
cols = None; rows = []
for line in open(f'{OUT}/raw/dl/EEM_dwarf_UBVIJHK_colors_Teff.txt'):
    if line.startswith('#SpT') and cols is None: cols = line[1:].split(); continue
    if cols and line[:1] in 'OBAFGKMLTY' and not line.startswith('#'):
        s = line.split()
        if len(s) >= len(cols)-1: rows.append(s[:len(cols)])
        if line.startswith('Y'): pass
    if cols and line.startswith('#') and rows: break
eem = pd.DataFrame(rows, columns=cols[:len(rows[0])]).replace({'...': np.nan, '.....': np.nan, '....': np.nan})
for c in ['Teff', 'BCv', 'Bp-Rp', 'M_G', 'V-Ks', 'J-H', 'H-Ks', 'M_Ks', 'Msun', 'R_Rsun', 'logL']: eem[c] = pd.to_numeric(eem[c], errors='coerce')
e = eem[eem['Bp-Rp'].notna() & eem.SpT.str.match(r'^(K[5-9]|M[0-9])')].sort_values('Bp-Rp')
f = lambda col: float(interp1d(e['Bp-Rp'], e[col])(bprp))
MS_G = f('M_G'); Teff_eem = f('Teff')
slope = (interp1d(e['Bp-Rp'], e['M_G'])(bprp+0.01) - interp1d(e['Bp-Rp'], e['M_G'])(bprp-0.01))/0.02
BCK = float(interp1d(e['Bp-Rp'], e.BCv + e['V-Ks'])(bprp)); BCJ = float(interp1d(e['Bp-Rp'], e.BCv + e['V-Ks'] - e['J-H'] - e['H-Ks'])(bprp))
print(f'\nEEM dwarf sequence at BP-RP={bprp:.3f}: M_G(MS) = {MS_G:.3f}, Teff = {Teff_eem:.0f} K, slope dM_G/d(BP-RP) = {slope:.2f}, BC_Ks = {BCK:.3f}, BC_J = {BCJ:.3f}')
print('  bracketing rows:'); print(e[(e['Bp-Rp'] > 2.6) & (e['Bp-Rp'] < 3.2)][['SpT', 'Teff', 'Bp-Rp', 'M_G', 'BCv', 'V-Ks', 'M_Ks', 'R_Rsun', 'Msun']].to_string(index=False))
dMG_eem = MS_G - MG
# ---- 100 pc sample: empirical sequence and scatter in a colour bin
bg = pd.read_csv(f'{OUT}/raw/gaia_100pc_random10pct.csv.gz'); bg['MG'] = bg.phot_g_mean_mag + 5*np.log10(bg.parallax/100)
cb = bg[np.abs(bg.bp_rp - bprp) < 0.05]
# residual w.r.t. the EEM sequence for each star, to remove the slope inside the bin
res = interp1d(e['Bp-Rp'], e['M_G'])(cb.bp_rp) - cb.MG   # positive = brighter than MS
med = np.median(res); mad = 1.4826*np.median(np.abs(res - med))
q16, q84 = np.percentile(res, [16, 84])
print(f'\n100-pc random sample, |BP-RP - {bprp:.3f}| < 0.05: N = {len(cb)}; height above EEM MS: median {med:.3f}, robust sigma {mad:.3f}, '
      f'16-84%: {q16:.3f}..{q84:.3f}')
print(f'  fraction of these stars >= {dMG_eem:.2f} mag above the EEM MS: {(res >= dMG_eem).mean():.4f} ({(res >= dMG_eem).sum()}/{len(cb)}); '
      f'>= 0.753 mag: {(res >= 0.753).mean():.3f}')
dMG_emp = dMG_eem - med
sig_tot = np.sqrt(mad**2 + (slope*ebprp)**2 + edmod**2 + eG**2)
print(f'Height of target above MS: vs EEM {dMG_eem:.3f} mag; vs 100-pc median {dMG_emp:.3f} mag; uncertainty (MS robust scatter + colour + parallax) {sig_tot:.3f} mag')
print(f'  excess over the equal-mass binary sequence (MS-0.753): {dMG_eem-0.753:.3f} (EEM), {dMG_emp-0.753:.3f} (100-pc median); '
      f'in units of sigma: {(dMG_emp-0.753)/sig_tot:.2f}')
# ---- luminosity, Teff, radius (MC)
Mbol_sun = 4.74
Teff = rng.normal(Teff_eem, 150, N)
BCk_s = BCK + rng.normal(0, 0.10, N)   # adopted 0.10 mag systematic uncertainty on BC_K for a young M4
MKs = tm.ks_m + rng.normal(0, tm.ks_msigcom, N) - (5*np.log10(1000/rng.normal(plx, eplx, N)) - 5)
L = 10**(-0.4*(MKs + BCk_s - Mbol_sun))
LJ = 10**(-0.4*(MJ + BCJ - Mbol_sun))
R = np.sqrt(L)*(5772/Teff)**2
pc = lambda x: np.percentile(x, [16, 50, 84])
def fmt(x, nd=3):
    a, b, c = pc(x); return f'{b:.{nd}f} +{c-b:.{nd}f} -{b-a:.{nd}f}'
print(f'\nL_bol (Ks, BC_K={BCK:.3f}+-0.10): {fmt(L, 4)} L_sun; from J (BC_J={BCJ:.3f}): {LJ:.4f}; TIC v8 L = {tic.lum:.4f} +- {tic.e_lum:.4f}')
print(f'Teff adopted: {Teff_eem:.0f} +- 150 K (EEM dwarf BP-RP scale). Cross-checks: TIC v8 {tic.Teff:.0f}+-{tic.e_Teff:.0f}; Gaia MSC teff1 {3327.6:.0f}; GSP-Phot {g.teff_gspphot:.0f} (with A_G=0.72, unreliable)')
print(f'R (Stefan-Boltzmann, single star) = {fmt(R)} R_sun; equal-mass binary (each L/2): {fmt(R/np.sqrt(2))}')
# ---- BHAC15 track interpolation in (log Teff, log L)
tr = read_tracks(); sel = (tr['M'] >= 0.05) & (tr['M'] <= 0.8) & (tr['logt'] >= 6.0) & (tr['logt'] <= 9.7)
# resample each track onto a common log-age grid
lt = np.arange(6.0, 9.7, 0.005); pts, vals = [], []
for m in np.unique(tr['M'][sel]):
    k = sel & (tr['M'] == m)
    if k.sum() < 5: continue
    T_i = np.interp(lt, tr['logt'][k], tr['Teff'][k]); L_i = np.interp(lt, tr['logt'][k], tr['logL'][k])
    ok = (lt >= tr['logt'][k].min()) & (lt <= tr['logt'][k].max())
    pts += list(zip(np.log10(T_i[ok]), L_i[ok])); vals += list(zip(np.full(ok.sum(), m), lt[ok]))
pts = np.array(pts); vals = np.array(vals)
# restrict to pre-main-sequence + main sequence part where (Teff, L) -> (M, t) is single-valued: ages <= 2 Gyr
k = vals[:, 1] <= np.log10(2e9); ip = LinearNDInterpolator(pts[k], vals[k])
masses_avail = np.unique(tr['M'][sel]); print('\nBHAC15 track masses used:', masses_avail[(masses_avail > 0.09) & (masses_avail < 0.6)])
def hr_fit(L, T, label):
    mt = ip(np.log10(T), np.log10(L)); good = np.isfinite(mt[:, 0])
    M_, A_ = mt[good, 0], 10**mt[good, 1]/1e6
    print(f'{label}: BHAC15 (Teff,L) -> M = {fmt(M_)} Msun, age = {fmt(A_, 1)} Myr  (valid {good.mean()*100:.1f}% of draws; '
          f'95% range age {np.percentile(A_, 2.5):.1f}-{np.percentile(A_, 97.5):.1f} Myr)')
    return M_, A_, good
M1, A1, g1 = hr_fit(L, Teff, 'Single star')
M2, A2, g2 = hr_fit(L/2, Teff, 'Equal-mass binary (each component)')
# ---- CMD isochrone ages
iso, _ = read_iso(); ages = sorted(iso)
def iso_MG_at(col, a):
    d = iso[a]; c = d['G_BP'] - d['G_RP']; o = np.argsort(c); return np.interp(col, c[o], d['G'][o], left=np.nan, right=np.nan)
def iso_mass_at(col, a):
    d = iso[a]; c = d['G_BP'] - d['G_RP']; o = np.argsort(c); return np.interp(col, c[o], d['M/Ms'][o], left=np.nan, right=np.nan)
print('\nBHAC15 Gaia isochrones at the target colour BP-RP = %.3f:' % bprp)
tab = []
for a in ages:
    tab.append((a*1e3, iso_MG_at(bprp, a), iso_mass_at(bprp, a)))
    if a*1e3 in (5, 10, 15, 20, 25, 30, 40, 50, 80, 100, 120, 200, 1000, 5000): print(f'  {a*1e3:7.0f} Myr: M_G = {tab[-1][1]:.3f}, mass = {tab[-1][2]:.3f}')
tab = np.array(tab); okk = np.isfinite(tab[:, 1])
# model MS offset: BHAC15 1 Gyr vs EEM at this colour
off = iso_MG_at(bprp, 1.0) - MS_G
print(f'  BHAC15 1-Gyr M_G minus EEM M_G at this colour: {off:+.3f} mag (model colour/magnitude mismatch)')
def cmd_age(mg, col):
    f_ = interp1d(tab[okk, 1][::-1], np.log10(tab[okk, 0])[::-1], bounds_error=False)  # M_G increases with age
    return 10**f_(mg)
cols_mc = rng.normal(bprp, 0.02, 20000)  # 0.02 mag colour uncertainty (calibration/variability)
for lab, mg in [('single', MG), ('equal-mass binary', MG + 0.753)]:
    a_raw = np.array([cmd_age(mg, c) for c in [bprp]])[0]
    # differential: shift model so that its 1 Gyr isochrone matches the EEM MS at this colour
    a_dif = cmd_age(mg + off, bprp)
    print(f'  CMD age ({lab}): raw BHAC15 colours {a_raw:.1f} Myr; after shifting models so 1 Gyr = EEM MS: {a_dif:.1f} Myr')
# ---- densities
rho_sun = 1.41
rM = rng.normal(tic.mass, tic.e_mass, N); rR = rng.normal(tic.rad, tic.e_rad, N)
rho_tic = rM/rR**3*rho_sun
print(f'\nrho_star (TIC v8 MS values M={tic.mass:.3f}+-{tic.e_mass:.3f}, R={tic.rad:.3f}+-{tic.e_rad:.3f}): {fmt(rho_tic, 2)} g/cm^3 (TIC rho column {tic.rho:.2f} rho_sun = {tic.rho*rho_sun:.2f} g/cm^3)')
rho_y = M1/R[g1]**3*rho_sun
print(f'rho_star (young single-star solution, BHAC15 mass + SB radius, correlated draws): {fmt(rho_y, 2)} g/cm^3')
# mass from tracks for binary: each component, radius R/sqrt2
rho_b = M2/(R[g2]/np.sqrt(2))**3*rho_sun
print(f'rho_star (equal-mass binary, host = one component): {fmt(rho_b, 2)} g/cm^3')
# ---- insolation helper for P = 3.962060 d
P = 3.962060; Gc = 6.674e-11; Ms = 1.989e30; au = 1.496e11
for lab, Mx, Lx in [('young single', M1, L[g1]), ('TIC MS', rM, np.full(N, tic.lum))]:
    a = (Gc*Mx*Ms*(P*86400)**2/(4*np.pi**2))**(1/3)/au
    S = Lx/a**2; Teq = 278.6*Lx**0.25/np.sqrt(a)   # zero albedo, full redistribution
    print(f'{lab}: a = {fmt(a, 4)} au, S = {fmt(S, 1)} S_earth, T_eq(A=0) = {fmt(Teq, 0)} K')
pd.DataFrame(dict(L=L[:20000], Teff=Teff[:20000], R=R[:20000])).to_csv(f'{OUT}/raw/mc_LTR.csv', index=False)
np.savez(f'{OUT}/raw/stellar_mc.npz', M1=M1, A1=A1, M2=M2, A2=A2, rho_y=rho_y, rho_tic=rho_tic, R=R, L=L)
# ---- differential ages: compare the observed height above the empirical MS with the height of each BHAC15 isochrone
# above the BHAC15 1-Gyr isochrone (removes the model colour/Teff-scale offsets to first order)
print('\nDifferential ages (height above MS, model vs. observed):')
def iso_logL_at_T(T, a):
    d = iso[a]; o = np.argsort(d['Teff']); return np.interp(T, d['Teff'][o], d['L/Ls'][o], left=np.nan, right=np.nan)
dlogL_obs = np.log10(np.median(L)) - float(interp1d(e.Teff[::-1], e.logL[::-1])(Teff_eem))
dM_iso = np.array([iso_MG_at(bprp, 1.0) - iso_MG_at(bprp, a) for a in ages]); dL_iso = np.array([iso_logL_at_T(Teff_eem, a) - iso_logL_at_T(Teff_eem, 1.0) for a in ages])
la = np.log10(np.array(ages)*1e3)
def age_from(d_obs, d_model):
    k = np.isfinite(d_model) & (np.array(ages) <= 1.0)
    return 10**np.interp(-d_obs, -d_model[k], la[k])   # d_model decreases with age
print(f'  observed log L above EEM MS at Teff={Teff_eem:.0f} K: {dlogL_obs:.3f} dex (EEM logL at this Teff {float(interp1d(e.Teff[::-1], e.logL[::-1])(Teff_eem)):.3f})')
for lab, dm in [('dM_G = 1.177 (EEM MS)', 1.177), ('dM_G = 1.413 (100-pc median)', 1.413), ('dM_G - 1 sigma (0.77)', 0.77),
                ('dM_G + 1 sigma (1.59)', 1.59), ('binary: 1.177-0.753 = 0.424', 0.424), ('binary: 1.413-0.753 = 0.660', 0.660)]:
    print(f'  CMD-differential age for {lab}: {age_from(dm, dM_iso):.1f} Myr')
for lab, dl in [('single', dlogL_obs), ('equal-mass binary', dlogL_obs - np.log10(2))]:
    print(f'  HR-differential age ({lab}, dlogL = {dl:.3f}): {age_from(dl, dL_iso):.1f} Myr; '
          f'mass from BHAC15 isochrone at that age & Teff (raw): see tracks')
