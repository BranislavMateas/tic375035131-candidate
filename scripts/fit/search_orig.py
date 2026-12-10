import warnings; warnings.filterwarnings("ignore")
import numpy as np, numba as nb, json, sys, os, time
from wotan import flatten

def tdur(P,R,M):  # central transit duration [d]
    a=(M*(P/365.25)**2)**(1/3)*215.032  # in Rsun
    return P/np.pi*np.arcsin(np.minimum(1,R/a))

def prewhiten(t,r,maxit=5,thr=0.03):
    from astropy.timeseries import LombScargle
    nvar=0
    for it in range(maxit):
        ls=LombScargle(t,r)
        fr,pw=ls.autopower(minimum_frequency=0.5,maximum_frequency=20,samples_per_peak=5)
        i=np.argmax(pw)
        if pw[i]<thr: break
        f0=fr[i]
        X=[np.ones_like(t)]
        for h in (1,2,3): X+= [np.sin(2*np.pi*h*f0*t),np.cos(2*np.pi*h*f0*t)]
        X=np.array(X).T; c,*_=np.linalg.lstsq(X,r,rcond=None)
        r=r-X@c+c[0]; nvar+=1
    return r

def prep(fn,R,M,binmin=20):
    z=np.load(fn); t=z['t']; f=z['f'].astype(float); s=z['s']
    win=float(np.clip(3*tdur(60,R,M),0.5,1.5))
    out_t=[];out_f=[];out_s=[]
    for sec in np.unique(s):
        m=s==sec; tt=t[m]; ff=f[m]
        if len(tt)<100: continue
        r=flatten(tt,ff,method='biweight',window_length=win,break_tolerance=0.4,edge_cutoff=0.)-1
        ok=np.isfinite(r)
        tt,r=tt[ok],r[ok]
        mad=1.4826*np.median(np.abs(r-np.median(r)))
        ok=r<4*mad                       # clip upward outliers only
        tt,r=tt[ok],r[ok]
        r=prewhiten(tt,r)
        # local noise per point (running mad over ~1 day) for weights
        out_t.append(tt);out_f.append(r);out_s.append(np.full(len(tt),sec))
    t=np.concatenate(out_t);f=np.concatenate(out_f);s=np.concatenate(out_s)
    return t,f,s,win

def tobins(t,f,s,binmin):
    # bin to binmin, weights from per-sector scatter of binned flux
    b=np.floor((t-t[0])/(binmin/1440)).astype(np.int64)
    u,inv,cnt=np.unique(b,return_inverse=True,return_counts=True)
    tb=np.bincount(inv,t)/cnt; fb=np.bincount(inv,f)/cnt
    sb=np.round(np.bincount(inv,s)/cnt).astype(int)
    w=np.zeros_like(fb)
    for sec in np.unique(sb):
        m=sb==sec; x=fb[m]
        sig=1.4826*np.median(np.abs(x-np.median(x)))
        w[m]=1/max(sig,1e-6)**2
    fb=fb-np.sum(fb*w)/np.sum(w)
    return tb,fb,w,sb

@nb.njit(cache=True,fastmath=True)
def bls(t,f,w,periods,durs_frac,tc_arr,binw_arr):
    np_=len(periods); nd=len(durs_frac)
    best=np.zeros(np_); bt0=np.zeros(np_); bdur=np.zeros(np_); bdep=np.zeros(np_)
    wf=w*f
    for i in range(np_):
        P=periods[i]; bw=binw_arr[i]; nbins=int(np.ceil(P/bw))
        sf=np.zeros(nbins); sw=np.zeros(nbins)
        invP=1.0/P; scale=nbins
        for j in range(len(t)):
            x=t[j]*invP; x-=np.floor(x)
            k=int(x*scale)
            if k>=nbins: k=nbins-1
            sf[k]+=wf[j]; sw[k]+=w[j]
        bw=P/nbins
        bsnr=0.;b0=0.;bd=0.;bdp=0.
        for di in range(nd):
            L=int(round(durs_frac[di]*tc_arr[i]/bw))
            Lmin=int(np.ceil((0.5/24)/bw))
            if L<Lmin: L=Lmin
            if L>nbins//2: continue
            cf=0.;cw=0.
            for k in range(L): cf+=sf[k];cw+=sw[k]
            for k0 in range(nbins):
                if cw>0:
                    snr=-cf/np.sqrt(cw)
                    if snr>bsnr: bsnr=snr;b0=(k0+L/2)*bw;bd=L*bw;bdp=-cf/cw
                kn=k0+L
                if kn>=nbins: kn-=nbins
                cf+=sf[kn]-sf[k0];cw+=sw[kn]-sw[k0]
        best[i]=bsnr;bt0[i]=b0;bdur[i]=bd;bdep[i]=bdp
    return best,bt0,bdur,bdep

def period_grid(R,M,T,Pmin=0.5,Pmax=40.,tol=1.6):
    P=[Pmin]
    while P[-1]<Pmax:
        P.append(P[-1]*(1+tdur(P[-1],R,M)/(tol*T)))
    return np.array(P)

@nb.njit(cache=True)
def single_events(t,f,w,widths):
    # box SES at each data time for each width; returns best snr per point
    n=len(t); out=np.zeros(n); outw=np.zeros(n)
    for wi in range(len(widths)):
        h=widths[wi]/2; lo=0; hi=0; cf=0.; cw=0.
        for i in range(n):
            while hi<n and t[hi]<=t[i]+h: cf+=w[hi]*f[hi];cw+=w[hi];hi+=1
            while t[lo]<t[i]-h: cf-=w[lo]*f[lo];cw-=w[lo];lo+=1
            if cw>0:
                # require reasonable coverage
                snr=-cf/np.sqrt(cw)
                if snr>out[i]: out[i]=snr; outw[i]=widths[wi]
    return out,outw

def run(fn,R,M):
    t0_=time.time()
    t,f,s,win=prep(fn,R,M)
    tb,fb,w,sb=tobins(t,f,s,30)
    T=tb[-1]-tb[0]; tref=tb[0]; tt=tb-tref
    P=period_grid(R,M,T)
    tc=tdur(P,R,M); bw=np.maximum(tc/3,10/1440)
    from scipy.ndimage import median_filter
    peaks=[]; keep=np.ones(len(tt),bool)
    for it in range(3):
        snr,bt0,bdur,bdep=bls(tt[keep],fb[keep],w[keep],P,np.array([0.4,0.7,1.0,1.35]),tc,bw)
        k=min(2001,len(snr)//10*2+1)
        med=median_filter(snr,k,mode='nearest'); dev=snr-med
        mad=median_filter(np.abs(dev),k,mode='nearest')*1.4826
        mad=np.maximum(mad,0.5*1.4826*np.median(np.abs(dev)))
        sde=dev/mad
        valid=(P>0.52)&(P<38.5)
        i=int(np.argmax(np.where(valid,sde,-1e9))); p=P[i]; x=tt[keep]
        inn=np.abs(((x-bt0[i]+p/2)%p)-p/2)<bdur[i]/2
        ntr=len(np.unique(np.round((x[inn]-bt0[i])/p)))
        # second-best independent peak for reference
        peaks.append(dict(it=it,P=float(p),t0=float(bt0[i]+tref),dur_h=float(bdur[i]*24),depth_ppm=float(bdep[i]*1e6),snr=float(snr[i]),sde=float(sde[i]),ntr=int(ntr)))
        if sde[i]<9: break
        if any(abs(p/q['P']-round(p/q['P']))<0.003 and round(p/q['P'])>0 for q in peaks[:-1]) or any(abs(q['P']/p-round(q['P']/p))<0.003 for q in peaks[:-1]):
            peaks[-1]['repeat']=True; break
        allin=np.abs(((tt-bt0[i]+p/2)%p)-p/2)<bdur[i]
        keep&=~allin
    # single-event search on 10-min data
    w10=np.zeros_like(f)
    for sec in np.unique(s):
        m=s==sec; x=f[m]; w10[m]=1/max(1.4826*np.median(np.abs(x-np.median(x))),1e-6)**2
    wid=np.array([1,1.5,2,3,4,5])/24; wid=wid[wid<=win/3+1e-9]
    ses,sesw=single_events(t,f,w10,wid)
    sesi,_=single_events(t,-f,w10,wid)
    inv_max=float(np.max(sesi)); inv_99=float(np.percentile(sesi,99.9))
    # pick distinct events > 7
    ev=[]; idx=np.argsort(-ses)
    for i in idx[:2000]:
        if ses[i]<7 or len(ev)>=8: break
        if any(abs(t[i]-e['t'])<0.5 for e in ev): continue
        m=np.abs(t-t[i])<sesw[i]/2
        ev.append(dict(t=float(t[i]),ses=float(ses[i]),w_h=float(sesw[i]*24),depth_ppm=float(-np.mean(f[m])*1e6),n=int(m.sum())))
    noise=float(np.median([1/np.sqrt(x) for x in w[:: max(1,len(w)//1000)]]))
    return dict(inv_max=inv_max,inv_999=inv_99,ses_999=float(np.percentile(ses,99.9)),win=win,nper=len(P),T=float(T),npts=len(tb),noise20_ppm=noise*1e6,peaks=peaks,events=ev,sec=float(time.time()-t0_))

if __name__=='__main__':
    import pandas as pd
    from concurrent.futures import ProcessPoolExecutor
    lcdir,outfn,nw=sys.argv[1],sys.argv[2],int(sys.argv[3])
    d=pd.read_pickle(os.path.join(os.path.dirname(__file__),'..','tic_sel.pkl'))
    done=set()
    if os.path.exists(outfn):
        for l in open(outfn): done.add(json.loads(l)['tic'])
    def job(tic):
        r=d.loc[tic]; R=float(r.rad) if np.isfinite(r.rad) else 0.5; M=float(r['mass']) if np.isfinite(r['mass']) else R
        try: res=run(f'{lcdir}/{tic}.npz',R,M)
        except Exception as e: res=dict(err=str(e))
        res.update(tic=int(tic),R=R,M=M,Tmag=float(r.Tmag),Teff=float(r.Teff) if np.isfinite(r.Teff) else None)
        return res
    import glob
    while True:
        files=sorted(glob.glob(f'{lcdir}/*.npz'),key=os.path.getmtime)
        todo=[int(os.path.basename(x)[:-4]) for x in files if int(os.path.basename(x)[:-4]) not in done]
        if not todo:
            if os.path.exists(os.path.join(lcdir,'ALLDONE')): break
            time.sleep(30); continue
        with ProcessPoolExecutor(nw) as ex, open(outfn,'a') as fo:
            for res in ex.map(job,todo):
                fo.write(json.dumps(res)+'\n'); fo.flush(); done.add(res['tic'])
