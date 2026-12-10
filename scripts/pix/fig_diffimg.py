# Figure: stacked sky-frame difference image (32 FFI sectors) -> paper/figures/fig_diffimg.pdf
# usage: python fig_diffimg.py [suffix]   (suffix '' or '_clip6')
import sys,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle,Ellipse
W='/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437'; OUT=W+'/analysis/out/pix/'
SUF=sys.argv[1] if len(sys.argv)>1 else '_clip6'
d=np.load(OUT+f'diffimg_results{SUF}.npz'); Mn,Z,Rm=d['Mn'],d['Z'],float(d['Rm'])
G=pd.read_csv(OUT+'gaia_dr3_180as.csv'); t=G.iloc[0]
G['x']=(G.ra-t.ra)*np.cos(np.radians(t.dec))*3600; G['y']=(G.dec-t.dec)*3600
G.loc[0,'tmag']=13.4581
G=G[(np.abs(G.x)<Rm-2)&(np.abs(G.y)<Rm-2)&np.isfinite(G.tmag)]
cmap=LinearSegmentedColormap.from_list('div',['#1757ac','#257de0','#efefef','#ec4647','#a8282a'])
plt.rcParams.update({'font.size':8,'axes.linewidth':0.6,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
                     'font.family':'serif','mathtext.fontset':'dejavuserif'})
fig,axs=plt.subplots(1,2,figsize=(7.1,3.55),sharey=True)
ext=[-Rm,Rm,-Rm,Rm]
v1=np.nanmax(np.abs(Mn))*1e6; v2=np.nanmax(np.abs(Z))
ims=[axs[0].imshow(Mn*1e6,origin='lower',extent=ext,cmap=cmap,vmin=-v1,vmax=v1,interpolation='nearest'),
     axs[1].imshow(Z,origin='lower',extent=ext,cmap=cmap,vmin=-v2,vmax=v2,interpolation='nearest')]
labs=['out-of-transit $-$ in-transit flux / target flux [ppm]','signal-to-noise ratio']
named={5477414712199334016:('TIC 375035131',(28,30)),5477414677839595776:('TIC 375035134',(10,-40)),
       5477414673543374976:('TIC 375035130',(-35,28)),5477414677839595136:('TIC 375035137',(-30,-24))}
best=d['best']; Cpos=d['Cpos']
for k,(ax,im,lab) in enumerate(zip(axs,ims,labs)):
    cb=fig.colorbar(im,ax=ax,orientation='horizontal',fraction=0.05,pad=0.13,aspect=30); cb.set_label(lab,fontsize=7); cb.ax.tick_params(labelsize=6.5,width=0.5)
    ms=np.clip(1.6*(20.5-G.tmag.values),2.0,14)
    ax.scatter(G.x,G.y,s=ms**2,facecolors='none',edgecolors='#1f1f1f',linewidths=0.6,zorder=3)
    for sid,(nm,(tx,ty)) in named.items():
        g=G[G.source_id==sid].iloc[0]
        ax.annotate(nm,(g.x,g.y),xytext=(g.x+tx,g.y+ty),fontsize=6,ha='center',va='center',color='#1f1f1f',zorder=5,
                    arrowprops=dict(arrowstyle='-',lw=0.5,color='#1f1f1f',shrinkA=1,shrinkB=4),
                    bbox=dict(boxstyle='round,pad=0.15',fc='white',ec='none',alpha=0.75))
    # TESS pixel
    ax.add_patch(Rectangle((-Rm+8,-Rm+8),21,21,fill=False,ec='#1f1f1f',lw=0.8,zorder=4))
    ax.text(-Rm+8+10.5,-Rm+8+24.5,'TESS pixel',fontsize=5.5,ha='center',va='bottom',zorder=5,
            bbox=dict(boxstyle='round,pad=0.12',fc='white',ec='none',alpha=0.75))
    # compass
    cx,cy=Rm-42,-Rm+12
    ax.annotate('',xy=(cx,cy+22),xytext=(cx,cy),arrowprops=dict(arrowstyle='-|>',lw=0.7,color='#1f1f1f',mutation_scale=6))
    ax.annotate('',xy=(cx+22,cy),xytext=(cx,cy),arrowprops=dict(arrowstyle='-|>',lw=0.7,color='#1f1f1f',mutation_scale=6))
    ax.text(cx,cy+25,'N',fontsize=6,ha='center',va='bottom'); ax.text(cx+25,cy,'E',fontsize=6,ha='center',va='center')
    ax.set_xlim(Rm,-Rm); ax.set_ylim(-Rm,Rm); ax.set_aspect('equal')
    ax.set_xlabel(r'$\Delta\alpha\cos\delta$ [arcsec]')
    ax.text(0.03,0.97,'(a)' if k==0 else '(b)',transform=ax.transAxes,fontsize=8,va='top',ha='left')
# joint PRF-fit position with 1- and 3-sigma ellipses on SNR panel
vals,vecs=np.linalg.eigh(Cpos); ang=np.degrees(np.arctan2(vecs[1,1],vecs[0,1]))
for lev,ls in ((2.30,'-'),(11.83,':')):
    axs[1].add_patch(Ellipse(best,2*np.sqrt(lev*vals[1]),2*np.sqrt(lev*vals[0]),angle=ang,fill=False,ec='#1f1f1f',lw=0.6,ls=ls,zorder=4))
axs[0].set_ylabel(r'$\Delta\delta$ [arcsec]')
fig.tight_layout(pad=0.3,w_pad=0.6)
fig.savefig(W+'/paper/figures/fig_diffimg.pdf'); fig.savefig(OUT+f'fig_diffimg{SUF}.png',dpi=300)
print('saved',SUF,'v1',v1,'v2',v2)
