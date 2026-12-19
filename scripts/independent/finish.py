"""Create the numerical archive and both panels of the paper figure."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from windows import read,residual,SEED
from occult import STEP,profile,validate,loss
from summarize import analyze
from diagnostics import diagnostics


def check_exposure():
    k,b,u,v,t,p=.035,.45,.145,.486,99.21,3.962
    y=profile(k,b,u,v,t,p,1.)
    omega=2*np.pi/(1440*p)
    coeff=((1+k)**2-b*b)/np.sin(omega*t/2)**2

    def value(x):
        return 5.e5*loss(np.sqrt(b*b+coeff*np.sin(omega*x)**2),k,u,v)

    t2=np.arcsin(np.sqrt(((1-k)**2-b*b)/coeff))/omega
    x=np.arange(0.,t/2+2,.071)
    exact=np.array([quad(value,c-1,c+1,points=[t2,t/2],epsabs=.001)[0] for c in x])
    return np.max(abs(exact-np.interp(x/STEP,np.arange(len(y)),y)))


def figure(w,r):
    fit=r['shape']['fits']['full']['ld_regularized']
    vals=profile(*(fit[k] for k in ('k','b','u1','u2','t14_min','period_d')),1.)
    x=w['x']-fit['dt_min']-fit['dp_s']*w['n']/60
    model=-np.interp(abs(x)/STEP,np.arange(len(vals)),vals,right=0.)
    # Display the observations minus the fitted nuisance component.
    y=model+w['sigma']*residual(w,(w['y']-model)/w['sigma'])
    weights=1/w['sigma']**2
    edges=np.arange(-210,211,15)
    precis=np.histogram(x,edges,weights=weights)[0]
    means=np.histogram(x,edges,weights=weights*y)[0]/precis
    centers=(edges[:-1]+edges[1:])/120
    err=r['controls']['all']['scale']/np.sqrt(precis)
    r['figure']=dict(time_h=centers.tolist(),flux_ppm=means.tolist(),conditional_error_ppm=err.tolist())
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'pdf.fonttype':42,'axes.labelcolor':'#182838','axes.linewidth':.8})
    fig,(a,b)=plt.subplots(1,2,figsize=(8.4,3.4),gridspec_kw={'width_ratios':[1.45,1]},layout='constrained')
    navy,red,teal='#223854','#bc492a','#067873'
    for ax in (a,b):
        ax.grid(axis='y',color='#e5e9ec',lw=.6)
        ax.axhline(0,color='#8695a3',lw=.8)
        ax.set_axisbelow(True)
    a.set_title('(a)   Folded light curve',loc='left',fontweight='bold',fontsize=10)
    a.errorbar(centers,means,err,fmt='o',ms=3.5,color=navy,elinewidth=.85,capsize=1.5,label='15 min bins')
    time=np.linspace(-3.5,3.5,1801)
    a.plot(time,-np.interp(60*abs(time)/STEP,np.arange(len(vals)),vals,right=0.),
           lw=1.8,color=red,label='Non-grazing fit')
    a.set(xlim=(-3.5,3.5),xlabel='Time from mid-event (h)',ylabel='Relative flux (ppm)')
    a.legend(frameon=False,fontsize=8,ncol=2,loc='upper center')
    a.set_ylim(min(-1800,min(means-err)-110),max(means+err)+480)
    rot=r['rotation']
    b.set_title('(b)   Depth by rotation phase',loc='left',fontweight='bold',fontsize=10)
    total=rot['boxes']['0']
    depth,e=total['depth_ppm'],total['err_ppm']
    b.axhspan(depth-e,depth+e,color='#e7efef')
    b.axhline(depth,color=teal,ls='--',lw=1.,label='All phases')
    for key,label,dx,col,fmt in [('sector_maximum','Sector maximum',-.028,teal,'o'),
                                 ('fixed_btjd_zero','Fixed epoch',.028,navy,'s')]:
        bins=rot[key]['bins']
        b.errorbar(np.arange(.125,1.,.25)+dx,[c['depth_ppm'] for c in bins],
                   [c['err_ppm'] for c in bins],fmt=fmt,ms=4.5,capsize=2,color=col,label=label,lw=1.)
    b.set(xlim=(0,1),ylim=(-120,2350),xticks=np.arange(0,1.01,.25),
          xlabel='Rotation phase (cycles)',ylabel='90 min box depth (ppm)')
    b.legend(loc='upper right',frameon=False,fontsize=8,ncol=1)
    fig.savefig('remeasure.pdf',metadata={'CreationDate':None})
    if '--check' in sys.argv:
        fig.savefig('figure_check.png',dpi=150)
    plt.close(fig)


def main(path):
    r=json.loads(Path('controls.json').read_text())
    rows=read(path)
    r['input']=dict(tic=375035131,n_sectors=len(rows),n_cadences=sum(len(t) for _,t,*_ in rows),
                    sectors={sec:dict(n=len(t),sigma_ppm=s,rejected=int(c)) for sec,t,y,s,c in rows})
    r['settings']=dict(seed=SEED,rotation_d=.928,cadence_min=2,box_min=90,reference_bjd_tdb=2457000,
                       logg_cgs=[4.5,5],radius_Rsun=[.49,.05],teff_K=3220,u1=[.145,.1],u2=[.486,.1],
                       k_limits=[.005,.5],density_limits_g_cm3=[.1,100],timing_halfwidth_min=[30,60],
                       period_halfwidth_s=[6,12],alt_light_fraction_limits=[.0001,1],
                       shift_rotations=10,season_half_range_min=40,season_step_min=.25,
                       n_adaptations=2,draws_per_repeat=32768,wide_draws_per_repeat=65536)
    r['numerics']=validate()
    r['numerics']['exposure_max_error_ppm']=check_exposure()
    r['shape'],w=analyze(rows,r)
    r['wide_timing'],_=analyze(rows,r,'wide_')
    r.update(diagnostics(rows,w,r))
    r['period_shift_s']=86400*(r['wide_timing']['log_rho']['full']['period_d'][1]-
                              r['shape']['log_rho']['full']['period_d'][1])
    boxes=r['rotation']['boxes']
    r['rotation']['max_shift_abs_sigma']=max(abs(v['sigma']) for k,v in boxes.items() if k not in ('0','half'))
    figure(w,r)
    Path('results.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main(sys.argv[1])

