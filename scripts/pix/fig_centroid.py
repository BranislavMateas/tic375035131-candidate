# Figure: per-sector sky-frame in-transit centroid shifts, weighted mean with 1/2/3-sigma ellipses,
# and PRF-predicted shifts for each source hypothesis.  -> paper/figures/fig_centroid.pdf
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
W='/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437'; OUT=W+'/analysis/out/pix/'
R=np.load(OUT+'centroid_results.npz'); H=pd.read_csv(OUT+'centroid_hypotheses.csv')
obs=R['obs']; cov=R['cov_f']; mu=R['mu']; C=R['C']
Ci=np.array([np.linalg.inv(c) for c in cov])
def wm(pr): return np.linalg.solve(Ci.sum(0),np.einsum('nij,nj->i',Ci,pr))
plt.rcParams.update({'font.size':8,'axes.linewidth':0.6,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
                     'xtick.major.width':0.6,'ytick.major.width':0.6,'font.family':'serif','mathtext.fontset':'dejavuserif'})
fig,ax=plt.subplots(figsize=(3.4,3.4))
L=16
e=np.sqrt(np.array([c[0,0] for c in cov])),np.sqrt(np.array([c[1,1] for c in cov]))
ax.plot(obs[:,0],obs[:,1],'o',ms=2.6,color='#bdbdbd',mec='none',zorder=1,label=f'single sector ({len(obs)})')
me=(np.median(e[0]),np.median(e[1]))
ax.text(0.97,0.97,f'median single-sector $1\\sigma$:\n{me[0]:.1f} mas (RA), {me[1]:.1f} mas (Dec)',transform=ax.transAxes,fontsize=5.5,ha='right',va='top',color='#5e5e5e')
nout=np.sum((np.abs(obs[:,0])>L)|(np.abs(obs[:,1])>L))
# 1/2/3-sigma ellipses of the weighted mean (2-D: dchi2 = 2.30, 6.18, 11.83)
vals,vecs=np.linalg.eigh(C); ang=np.degrees(np.arctan2(vecs[1,1],vecs[0,1]))
for k,(lev,ls) in enumerate(((2.30,'-'),(6.18,'--'),(11.83,':'))):
    ax.add_patch(Ellipse(mu,2*np.sqrt(lev*vals[1]),2*np.sqrt(lev*vals[0]),angle=ang,fill=False,ec='k',lw=0.8,ls=ls,zorder=4))
ax.plot(*mu,'k+',ms=7,mew=1.0,zorder=5)
# other Gaia sources within 90" (predicted weighted-mean shifts)
oth=H[(H.name.isna())|(H.name=='')]
ax.plot(oth.pred_ra_mean,oth.pred_de_mean,'x',color='#4d4d4d',ms=2.8,mew=0.6,zorder=2,label='other Gaia DR3 sources $<90^{\\prime\\prime}$')
named=[('target','pred_target','TIC 375035131 (target)','o','#257de0'),('TIC 375035134','pred_134','TIC 375035134','s','#f47230'),
       ('TIC 375035130','pred_130','TIC 375035130','D','#00b894'),('TIC 375035137','pred_137','TIC 375035137','^','#6a4ce2')]
txt={'target':(-4.0,-4.6),'TIC 375035134':(8.5,9.5),'TIC 375035130':(9.0,-7.8),'TIC 375035137':(10.8,1.2)}
for key,arr,lab,mk,col in named:
    p=wm(R[arr]); ax.plot(*p,mk,ms=6,mfc=col,mec='white',mew=0.7,zorder=6,label=None)
    ax.annotate(lab,p,xytext=txt[key],textcoords='data',fontsize=6.3,ha='center',va='center',color='#1f1f1f',zorder=7,
                arrowprops=dict(arrowstyle='-',lw=0.5,color='#4d4d4d',shrinkA=1,shrinkB=3))
ax.axhline(0,color='#d9d9d9',lw=0.5,zorder=0); ax.axvline(0,color='#d9d9d9',lw=0.5,zorder=0)
ax.set_xlim(L,-L); ax.set_ylim(-L,L); ax.set_aspect('equal')
ax.set_xlabel(r'$\Delta\alpha\cos\delta$ [mas]  (E $\leftarrow$)'); ax.set_ylabel(r'$\Delta\delta$ [mas]')
from matplotlib.lines import Line2D
h,l=ax.get_legend_handles_labels()
h+= [Line2D([],[],color='k',marker='+',ms=6,lw=0.8,ls='-')]; l+=['weighted mean; 1, 2, 3$\\sigma$']
ax.legend(h,l,loc='lower left',fontsize=6,frameon=False,handletextpad=0.3,borderaxespad=0.3)
if nout: ax.text(0.98,0.02,f'{nout} sector(s) outside axes',transform=ax.transAxes,ha='right',va='bottom',fontsize=5.5,color='#7a7a7a')
fig.tight_layout(pad=0.3)
fig.savefig(W+'/paper/figures/fig_centroid.pdf'); fig.savefig(OUT+'fig_centroid.png',dpi=300)
print('mean',mu,'sig',np.sqrt(np.diag(C)),'n outside',nout,{k:wm(R[a]) for k,a,*_ in named})
