"""BHAC15 mass, Teff, R and density at fixed ages (association age range) for the measured L*.
Written by the lead author after the Gemini interim review (mass at 30-45 Myr vs the free-age 15-Myr solution)."""
import numpy as np
from bhac15 import read_tracks
tr=read_tracks(); Ms=np.unique(tr['M'])
def at_age(age_myr):
    out=[]
    for M in Ms:
        s=tr['M']==M; lt=tr['logt'][s]
        if lt.min()>np.log10(age_myr*1e6) or lt.max()<np.log10(age_myr*1e6): continue
        x=np.log10(age_myr*1e6)
        out.append((M,np.interp(x,lt,tr['logL'][s]),np.interp(x,lt,tr['Teff'][s]),np.interp(x,lt,tr['R'][s])))
    return np.array(out)
for L in (0.0211,0.0233,0.0255):
    for age in (20,30,34,40,45,60):
        a=at_age(age); a=a[np.argsort(a[:,1])]
        lL=np.log10(L); M=np.interp(lL,a[:,1],a[:,0]); T=np.interp(lL,a[:,1],a[:,2]); R=np.interp(lL,a[:,1],a[:,3])
        Rsb=np.sqrt(L)/(T/5772)**2
        rho=lambda m,r: 1.41*m/r**3
        print(f'L={L:.4f} age={age:3d} Myr: M={M:.3f} Teff={T:.0f} R_iso={R:.3f} rho_iso={rho(M,R):.2f} | with R_SB(Teff_iso)={Rsb:.3f}; with R=0.49: rho={rho(M,0.49):.2f}')
