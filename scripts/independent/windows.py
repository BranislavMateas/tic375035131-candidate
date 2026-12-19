"""Input, ephemeris location, polynomial projection and control experiments."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from astropy.io import fits
from numba import njit

SEED, ROT = 375035131, 0.928
MIN, SEC = 1440., 86400.
REF = 2600.
SEASONS = ('1-13', '27-39', '62-69', '87-98')


def mad(x):
    return 1.4826022185 * np.median(abs(x-np.median(x)))


def read(path):
    rows = []
    for path in sorted(Path(path).glob('*375035131*lc.fits')):
        with fits.open(path) as f:
            if f[0].header['TICID'] != 375035131:
                continue
            d = f[1].data
            good = (d['QUALITY']==0) & np.isfinite(d['TIME']) & np.isfinite(d['PDCSAP_FLUX'])
            t = d['TIME'][good].astype(float)
            y = d['PDCSAP_FLUX'][good].astype(float)
            y = 1e6*(y/np.median(y)-1)
            sigma = mad(np.diff(y)[np.diff(t)<2.1/MIN])/np.sqrt(2)
            keep = abs(y)<7*max(sigma,mad(y))
            rows.append((f[0].header['SECTOR'],t[keep],y[keep],sigma,len(y)-keep.sum()))
    assert len(rows)==41
    return rows


def cycles(rows, t0, p, shift=0.):
    return np.arange(np.floor((rows[0][1][0]-t0-shift)/p),
                     np.ceil((rows[-1][1][-1]-t0-shift)/p)+1).astype(int)


@njit(cache=True)
def score(t,y,centers,half,degree):
    # Return box coefficient numerator and precision before noise weighting.
    out = np.zeros((len(centers),2))
    x = np.empty(600)
    q = np.empty((degree+1,600))
    for j,c in enumerate(centers):
        a,b,l,r = np.searchsorted(t, np.array([c-half,c-45/MIN,c+45/MIN,c+half]))
        if l-b<23 or b-a<15 or r-l<15:
            continue
        n = r-a
        for i in range(n):
            x[i]=(t[a+i]-c)/half
            q[0,i]=1.
        norm = float(l-b)
        dot = -y[b:l].sum()
        for k in range(degree+1):
            if k>0:
                for i in range(n):
                    q[k,i]=x[i]*q[k-1,i]
                for h in range(k):
                    v=0.
                    for i in range(n):
                        v+=q[k,i]*q[h,i]
                    for i in range(n):
                        q[k,i]-=v*q[h,i]
            v=0.
            for i in range(n):
                v+=q[k,i]**2
            s=np.sqrt(v)
            dy=0.
            for i in range(n):
                q[k,i]/=s
                dy+=q[k,i]*y[a+i]
            db=-q[k,b-a:l-a].sum()
            norm-=db**2
            dot-=db*dy
        out[j,0]=dot
        out[j,1]=norm
    return out


def locate(rows):
    # Two-minute centre grid. Coherently sum at trial periods and phases.
    rows = [r for r in rows if r[0]<=69]
    start = rows[0][1][0]-1.
    grid = np.arange(start,rows[-1][1][-1]+1.,2/MIN)
    stack = np.zeros((len(grid),2))
    for _,t,y,s,_ in rows:
        a,b = np.searchsorted(grid,[t[0],t[-1]])
        stack[a:b]+=score(t,y,grid[a:b],4/24,1)/s**2
    best=(-np.inf,)
    epochs = cycles(rows,REF,3.962)
    for p in np.arange(3.956,3.968001,0.000005):
        # Only shifts near the predicted phase of each cycle.
        phase = np.arange(0,p,3/MIN)
        idx = np.rint((REF-start+epochs[:,None]*p+phase)*MIN/2).astype(int)
        idx = idx.clip(0,len(grid)-1)
        u,v = stack[idx].sum(0).T
        z = u/np.sqrt(np.maximum(v,1.e-30))
        j=z.argmax()
        best=max(best,(z[j],REF+phase[j],p))
    _,epoch,period=best
    win = collect(rows,epoch,period,4,1)
    def loss(par):
        a,dp,width=par
        x=abs(win['x']-a-dp*win['n']/60.)
        model=np.clip((width-x)/12+.5,0,1)/win['sigma']
        u,v = project_norm(win,model)
        return -u/np.sqrt(v) if v>0 else 0
    res=minimize(loss,[0.,0.,45.],method='Powell',bounds=[(-20,20),(-3,3),(20,75)])
    a,dp,_=res.x
    return epoch+a/MIN,period+dp/SEC


def collect(rows,epoch,period,h,d,shift=0.,harmonics=False):
    ns=cycles(rows,epoch,period,shift)
    ts=epoch+period*ns+shift
    chunks=[]
    for sec,t,y,s,_ in rows:
        season=np.searchsorted([13,39,69,98],sec)
        for i in np.flatnonzero((ts>=t[0]) & (ts<=t[-1])):
            a,b,l,r=np.searchsorted(t,ts[i]+np.array([-h*60,-45,45,h*60])/MIN)
            if l-b<23 or b-a<15 or r-l<15:
                continue
            x=(t[a:r]-ts[i])*MIN
            q=np.linalg.qr(np.vander(x/(60*h),d+1,increasing=True))[0]
            chunks.append((ns[i],sec,season,s,t[a:r],x,y[a:r],q))
    ids=np.cumsum([0]+[len(c[4]) for c in chunks])
    win=dict(bounds=ids,events=np.array([c[0] for c in chunks]))
    for j,k in enumerate(['n','sector','season','sigma','time','x','y','q']):
        arr=[c[j] for c in chunks]
        win[k]=np.repeat(arr,np.diff(ids)) if j<4 else np.concatenate(arr)
    rot=np.empty((0,len(win['y'])))
    if harmonics:
        rot=np.zeros((24,len(win['y'])))
        angle=2*np.pi*win['time']/ROT
        for i in range(4):
            mask=win['season']==i
            z=np.stack([fn(k*angle[mask]) for k in range(1,4) for fn in (np.cos,np.sin)],1)
            z/=win['sigma'][mask,None]
            for a,b in zip(ids[:-1],ids[1:]):
                if win['season'][a]==i:
                    q=win['q'][a:b]
                    off=a-ids[np.flatnonzero(win['season'][ids[:-1]]==i)[0]]
                    piece=z[off:off+b-a]
                    piece-=q@(q.T@piece)
            if z.size:
                rot[6*i:6*i+6,mask]=np.linalg.qr(z)[0].T
    win['rot']=rot
    win['resid']=residual(win,win['y']/win['sigma'])
    return win


def residual(w,f):
    out=f.copy()
    for a,b in zip(w['bounds'][:-1],w['bounds'][1:]):
        q=w['q'][a:b]
        out[a:b]-=q@(q.T@out[a:b])
    return out-w['rot'].T@(w['rot']@out)


def project_norm(w,f):
    r=residual(w,f)
    return -w['resid']@r,r@r


def boxes(rows,epoch,period,h,d,offsets):
    # offsets = start/end shifts in days for each control ephemeris
    ns=cycles(rows,epoch,period,2.)
    ts=epoch+period*ns
    shift=np.linspace(offsets[:,0],offsets[:,1],len(ts))
    centers=ts[:,None]+shift
    allscores=np.zeros((len(offsets),2))
    late=allscores.copy()
    for sec,t,y,s,_ in rows:
        keep=(centers>=t[0])&(centers<=t[-1])
        _,j=np.where(keep)
        val=score(t,y,centers[keep],h/24,d)/s**2
        for k in range(2):
            z=np.bincount(j,weights=val[:,k],minlength=len(offsets))
            allscores[:,k]+=z
            if sec>=87:
                late[:,k]+=z
    return allscores,late


def controls(rows,t0,p):
    shifts=np.linspace(.4,p-.4,80)
    trials={}
    for h in range(3,7):
        for d in range(1,5):
            u,v=boxes(rows,t0,p,h,d,np.stack([shifts]*2,axis=1))[0].T
            trials[(h,d)]=np.sqrt(np.mean((u/v)**2))
    h,d=min(trials,key=trials.get)
    offsets=np.random.default_rng(SEED).uniform(.4,p-.4,(1025,2))
    offsets[0]=0
    result=dict(half_window_h=h,degree=d,selection_rms_ppm={f'{a}h_deg{b}':v for (a,b),v in trials.items()})
    for key,pair in zip(['all','87-98'],boxes(rows,t0,p,h,d,offsets)):
        u,v=pair.T
        z=u/np.sqrt(v)
        factor=max(1.,np.sqrt(np.mean(z[1:]**2)))
        result[key]=dict(depth_ppm=u[0]/v[0],white_err_ppm=1/np.sqrt(v[0]),
                         scale=factor,empirical_err_ppm=factor/np.sqrt(v[0]),empirical_sigma=z[0]/factor,
                         rank=int(1+(z[1:]>=z[0]).sum()),n_control=len(z)-1,
                         control_mean_ppm=np.mean(u[1:]/v[1:]),control_max_white_sigma=z[1:].max())
    return result


if __name__=='__main__':
    import json
    rows=read(sys.argv[1])
    epoch,p=locate(rows)
    print(epoch,p,flush=True)
    spec=dict(discovery_epoch_btjd=epoch,discovery_period_d=p,
              controls=controls(rows,epoch,p))
    print(spec)
    Path('controls.json').write_text(json.dumps(spec,indent=2))

