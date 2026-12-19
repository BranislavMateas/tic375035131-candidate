"""Weighted summaries, conditional evidences and injection check."""
import numpy as np
from scipy.special import logsumexp
from numba import njit
from windows import SEED,MIN,SEC
from fit import MODES,PG,LD,unpack,LOGSPAN,PHYS,calc,setup
from occult import arguments,loss,G

NAMES=['dt_min','dp_s','k','b','u1','u2','t14_min','period_d','binary_fraction',
       'rho_g_cm3','mid_depth_ppm']


@njit(cache=True)
def physical(x,mode,p):
    z=np.empty((len(x),11))
    for j in range(len(x)):
        k,b,u,v,t14,orb,light=unpack(x[j],mode,p)
        z[j,:]=np.array([x[j,0],x[j,1],k,b,u,v,t14,orb,2*light if mode==2 else 0.,
                         np.exp(x[j,4]),1.e6*light*loss(b,k,u,v)])
    return z


def quantile(z,w):
    i=np.argsort(z)
    return np.interp([.16,.5,.84],np.cumsum(w[i])-.5*w[i],z[i]).tolist()


def summarize(z,lw,p,epoch,binary=False):
    w=np.exp(lw-logsumexp(lw))
    dt,dp=z[:,:2].T
    cycle=int(np.rint(-60*((dt-w@dt)*w)@dp/((dp-w@dp)**2@w)))
    t=epoch+cycle*p+(dt+dp*cycle/60.)/MIN
    out={k:quantile(v,w) for k,v in zip(NAMES,z.T)}
    if not binary:
        del out['binary_fraction']
        star=np.random.default_rng(SEED).normal(.49,.05,len(w))
        out['radius_Rearth']=quantile(z[:,2]*star*695700/6378.1,w)
        gravity=4*np.pi*G*z[:,9]*star*6.957e10/3
        out['circular_logg_cgs']=quantile(np.log10(gravity),w)
        out['fraction_logg_4p5_to_5']=w@((gravity>10**4.5)&(gravity<1.e5))
    out.update(epoch_cycle=cycle,t0_bjd_tdb=quantile(2457000+t,w),
               fixed_epoch_bjd_tdb=quantile(2457000+epoch+dt/MIN,w),
               covariance_d2=w@((t-w@t)*(dp-w@dp))/SEC,
               effective_draws=1/(w@w),max_weight=w.max())
    return out


def evaluate_fit(z,x,mode,p,scale,args,null,epoch):
    info=dict(zip(NAMES,z))
    info['epoch_bjd_tdb']=2457000+epoch+z[0]/MIN
    info['chi2']=null-2*calc(x[None,:],mode,p,scale,args)[0]
    info['delta_chi2']=null-info['chi2']
    return info


def analyze(rows,spec,prefix=""):
    epoch,p=spec['discovery_epoch_btjd'],spec['discovery_period_d']
    window,_,scale=setup(rows,spec)
    null=(window['resid']@window['resid'])/scale**2
    args=arguments(window)
    result=dict(quantile_order=[.16,.5,.84],prior_grazing=PG,physical_ld_mass=PHYS,
                reference_epoch_btjd=epoch,rotation_only_chi2=null,
                n_samples=len(window['x']),n_windows=len(window['events']),
                n_nuisance=(len(window['bounds'])-1)*window['q'].shape[1]+len(window['rot']))
    fits={}
    samples={}
    for mode,tag in enumerate(MODES):
        f=np.load(prefix+tag+'.npz')
        z=physical(f['x'],mode,p)
        opts=physical(f['opt'],mode,p)
        fits[tag]={key:evaluate_fit(z0,x0,mode,p,scale,args,null,epoch)
                   for key,z0,x0 in zip(('best','ld_regularized'),opts,f['opt'])}
        samples[tag]=(z,f['lw'],f['rep'],int(f['n']))
    result['fits']=fits
    result['chi2_range']=np.ptp([r['best']['chi2'] for r in fits.values()])
    pgflat=2*np.log(1.5/1.005)/.495-1  # non-grazing mass for uniform k
    for density in ('log_rho','linear_rho'):
        summary={}
        combined=[]
        for tag,(z,lw,rep,n) in samples.items():
            w=lw.copy()
            if density=='linear_rho':
                w+=np.log(z[:,9]*np.log(1000)/99.9)
            info=summarize(z,w,p,epoch,tag=='binary')
            info['ln_B_vs_rotation']=logsumexp(w)-np.log(2*n)
            info['ln_B_repeats']=[logsumexp(w[rep==j])-np.log(n) for j in range(2)]
            if tag!='binary':
                mass=1-PG if tag=='full' else PG
                combined.append((z,w+np.log(mass)))
                altmass=pgflat if tag=='full' else 1-pgflat
                dw=np.log(z[:,2]*LOGSPAN/.495*mass/altmass)
                info['ln_B_uniform_k']=logsumexp(w+dw)-np.log(2*n)
            else:
                dw=-np.log(z[:,8]*np.log(1.e4))
                info['ln_B_log_dilution']=logsumexp((w+dw)[z[:,8]>=1.e-4])-np.log(2*n)
            alt=w+dw
            if tag=='binary':
                alt[z[:,8]<1.e-4]=-np.inf
            info['ln_B_alt_repeats']=[logsumexp(alt[rep==j])-np.log(n) for j in range(2)]
            info['alt_effective_draws']=np.exp(2*logsumexp(alt)-logsumexp(2*alt))
            summary[tag]=info
        z,lw=map(np.concatenate,zip(*combined))
        info=summarize(z,lw,p,epoch)
        info['ln_B_vs_rotation']=logsumexp(lw)-np.log(2*n)
        info['grazing_probability']=np.exp(logsumexp(combined[1][1])-logsumexp(lw))
        summary['any']=info
        summary['ln_B_full_over_binary']=summary['full']['ln_B_vs_rotation']-summary['binary']['ln_B_vs_rotation']
        summary['ln_B_alt_size_over_log_dilution']=summary['full']['ln_B_uniform_k']-summary['binary']['ln_B_log_dilution']
        summary['ln_B_full_over_grazing']=summary['full']['ln_B_vs_rotation']-summary['grazing']['ln_B_vs_rotation']
        result[density]=summary
    if prefix:
        return result,window
    f=np.load('inject.npz')
    true=physical(np.array([[0.,0.,np.log(.035),.45/(1-.035),np.log(6),*LD]]),0,p)[0]
    result['injection']=dict(truth=dict(zip(NAMES,true)),shift_cycles=.43,
                             posterior=summarize(physical(f['x'],0,p),f['lw'],p,epoch+.43*p),
                             optimum=dict(zip(NAMES,physical(f['opt'],0,p)[1])))
    return result,window

