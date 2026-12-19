"""Rotation and season tests. A positive depth denotes a loss of light."""
import numpy as np
from scipy.stats import chi2
from windows import MIN,ROT,SEASONS,cycles,score
from occult import arguments,profile,evaluate,STEP


def stats(pair,scale):
    u,v=pair.sum(0)
    return dict(n_windows=len(pair),depth_ppm=u/v,err_ppm=scale/np.sqrt(v),
                sigma=u/np.sqrt(v)/scale)


def diff(a,b):
    d=a['depth_ppm']-b['depth_ppm']
    e=np.hypot(a['err_ppm'],b['err_ppm'])
    return dict(difference_ppm=d,err_ppm=e,sigma=d/e)


def rotation(rows,epoch,p,h,d,scale):
    # Sector phases are defined by the out-of-event fundamental maximum.
    ns=cycles(rows,epoch,p)
    ts=epoch+ns*p
    amps={}
    events=[]
    shifts={}
    for m in [*range(-10,11),'half']:
        shift=.5*p if m=='half' else ROT*m
        if m and abs(shift-p*round(shift/p))<(h+2)/24:
            continue
        chunks=[]
        for sec,t,y,s,_ in rows:
            c=ts+shift
            near=(c>t[0])&(c<t[-1])
            val=score(t,y,c[near],h/24,d)/s**2
            good=val[:,1]>0
            chunks.append(val[good])
            if not m:
                oot=abs((t-epoch+.5*p)%p-.5*p)>h/24
                a=2*np.pi*t[oot]/ROT
                mat=np.stack([np.ones(len(a)),np.cos(a),np.sin(a)],1)
                _,u,v=np.linalg.lstsq(mat,y[oot],rcond=None)[0]
                amps[sec]=np.hypot(u,v)
                zero=np.arctan2(v,u)/(2*np.pi)
                for n,center,pair in zip(ns[near][good],c[near][good],val[good]):
                    events.append([*pair,n,sec,(center/ROT)%1,(center/ROT-zero)%1])
        shifts[str(m)]=stats(np.concatenate(chunks),scale)
    a=np.array(events)
    pair=a[:,:2]
    result=dict(rotation_period_d=ROT,sector_semi_amplitude_ppm=amps,boxes=shifts)
    for name,i in [('fixed_btjd_zero',4),('sector_maximum',5)]:
        bins=[stats(pair[(a[:,i]*4).astype(int)==j],scale) for j in range(4)]
        test=sum(((b['depth_ppm']-shifts['0']['depth_ppm'])/b['err_ppm'])**2 for b in bins)
        result[name]=dict(bins=bins,chi2=test,dof=3,p_constant=chi2.sf(test,3))
    mid=np.median(list(amps.values()))
    high=np.array([amps[int(i)]>=mid for i in a[:,3]])
    odd=a[:,2]%2==1
    for name,mask in [('high_minus_low',high),('odd_minus_even',odd)]:
        one,two=stats(pair[mask],scale),stats(pair[~mask],scale)
        result[name]=dict(first=one,second=two,**diff(one,two))
    result['median_semi_amplitude_ppm']=mid
    return result


def season_fit(w,fit,scale):
    vals=profile(*(fit[k] for k in ('k','b','u1','u2','t14_min','period_d')),1.)
    args=arguments(w)
    delta=np.arange(-40.,40.01,.25)
    result={}
    for i,season in enumerate(SEASONS):
        u,v=np.array([evaluate(vals,fit['dt_min']+dt,fit['dp_s'],*args,i) for dt in delta]).T
        depth=fit['mid_depth_ppm']
        amp=u/v
        power=np.maximum(u,0.)**2/v/scale**2
        j=power.argmax()
        ok=power>=power[j]-1
        # Profile over shift for depth, with the same delta-chi-square cutoff.
        rad=scale*np.sqrt(np.maximum(0,power-power[j]+1)/v)
        result[season]=dict(offset_min=delta[j],interval_min=[min(delta[ok]),max(delta[ok])],
                            touches_limit=bool(ok[0] or ok[-1]),
                            disconnected=bool(np.any(np.diff(np.flatnonzero(ok))>1)),
                            depth_ppm=depth*amp[j],
                            interval_ppm=[depth*min((amp-rad)[ok]),depth*max((amp+rad)[ok])],
                            fixed_time_depth_ppm=depth*amp[len(delta)//2],
                            fixed_time_err_ppm=depth*scale/np.sqrt(v[len(delta)//2]),
                            n_fit_windows=int(np.sum(w['season'][w['bounds'][:-1]]==i)))
    return result


def counts(rows,w,epoch,p,t14):
    ns=cycles(rows,epoch,p)
    centers=epoch+ns*p
    obs=set()
    by_season={k:set() for k in SEASONS}
    n=0
    for sec,t,*_ in rows:
        a=np.searchsorted(t,centers-.5*t14/MIN)
        b=np.searchsorted(t,centers+.5*t14/MIN)
        obs.update(ns[b>a])
        n+=sum(b-a)
        by_season[SEASONS[np.searchsorted([13,39,69,98],sec)]].update(ns[b>a])
    return dict(n_observed=len(obs),n_observed_by_season={k:len(v) for k,v in by_season.items()},
                n_cadences=int(n),n_fitted=len(obs.intersection(w['events'])))


def diagnostics(rows,w,spec):
    fit=spec['shape']['fits']['full']['ld_regularized']
    epoch,p=fit['epoch_bjd_tdb']-2457000,fit['period_d']
    c=spec['controls']
    h,d,scale=c['half_window_h'],c['degree'],c['all']['scale']
    out=dict(rotation=rotation(rows,epoch,p,h,d,scale),seasons=season_fit(w,fit,scale))
    out['events']=counts(rows,w,epoch,p,fit['t14_min'])
    med=spec['shape']['log_rho']['full']
    out['events_at_posterior_medians']=counts(rows,w,med['fixed_epoch_bjd_tdb'][1]-2457000,
                                                med['period_d'][1],med['t14_min'][1])
    return out

