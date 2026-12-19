"""Adaptive importance integration in three disjoint geometries."""
import sys
import json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, gammaln, ndtr
from scipy.optimize import minimize
from scipy.integrate import quad
from windows import read,collect,MIN,SEC,SEED
from occult import profile,evaluate,arguments,G,loss
from numba import njit

MODES=('full','grazing','binary')
SPAN=1.
LOGK=np.log([.005,.5])
LOGR=np.log([.1,100])
LOGSPAN=np.log(100.)
PG=2*np.log(1.5/1.005)/LOGSPAN
LD=np.array([.145,.486])
PHYS=quad(lambda u: np.exp(-.5*((u-LD[0])/.1)**2)/(.1*np.sqrt(2*np.pi))*
          (ndtr((1-u-LD[1])/.1)-ndtr((-.5*u-LD[1])/.1)),0,2)[0]


@njit(cache=True)
def unpack(x,mode,p):
    dt,dp,A,g,lr,u,v=x
    p=p+dp/SEC
    rho=np.exp(lr)
    light=1.
    if mode==0:
        k=np.exp(A)
        b=(1-k)*g
    elif mode==1:
        k=np.exp(A-.75*g)
        b=1+k-2*k*np.exp(g)
    else:
        p*=2
        k=1.
        b=2*(1-np.exp(g))
        light=.5*np.exp(A-1.5*g)
    a2=(G*rho*(p*SEC)**2*(2 if mode==2 else 1)/(3*np.pi))**(2/3)
    t14=p*MIN/np.pi*np.arcsin(np.sqrt(max(0.,((1+k)**2-b*b)/(a2-b*b))))
    return k,b,u,v,t14,p,light


def bounds(x,mode):
    a=x[:,2]-(.75*mode)*x[:,3]
    return ((abs(x[:,0])<=30*SPAN)&(abs(x[:,1])<=6*SPAN)&
            ((a<=0) if mode==2 else ((a>=LOGK[0])&(a<=LOGK[1])))&
            ((x[:,3]<=0) if mode else ((x[:,3]>=0)&(x[:,3]<=1)))&
            (x[:,4]>=LOGR[0])&(x[:,4]<=LOGR[1]))


def logbase(x,mode):
    # Reference generator is normalized before geometry and intensity cuts.
    logp=-np.log(60*12*SPAN**2*np.log(1000)*2*np.pi*.1**2)-.5*(((x[:,5:]-LD)/.1)**2).sum(1)
    if mode==2:
        logp+=x[:,2]-1.5*x[:,3]  # uniform binary light fraction
    else:
        logp-=np.log(LOGSPAN)
    if mode:
        logp+=x[:,3]
    return np.where(bounds(x,mode),logp,-np.inf)


def prior(x,mode,base):
    ld=(x[:,5]>=0)&(x[:,5]+x[:,6]<=1)&(x[:,5]+2*x[:,6]>=0)
    if mode==2:
        geom=1.
    else:
        k=np.exp(np.clip(x[:,2]-.75*mode*x[:,3],-100,10))
        geom=2*k/(1+k)/PG if mode else (1-k)/(1+k)/(1-PG)
    return np.where(ld,base+np.log(np.maximum(geom,1.e-200)/PHYS),-np.inf)


@njit(cache=True)
def calc(x,mode,p,scale,args):
    result=np.empty(len(x))
    for j in range(len(x)):
        pars=unpack(x[j],mode,p)
        vals=profile(*pars)
        dot,norm=evaluate(vals,x[j,0],x[j,1],*args)
        result[j]=(dot-.5*norm)/scale**2
    return result


def generate(rng,n,mode):
    x=rng.random((n,7))
    x[:,:2]=(x[:,:2]-.5)*[60,12]*SPAN
    x[:,2]=np.log(x[:,2]) if mode==2 else LOGK[0]+LOGSPAN*x[:,2]
    if mode:
        x[:,3]=np.log(x[:,3])
        x[:,2]+=.75*mode*x[:,3]
    x[:,4]=LOGR[0]+np.log(1000.)*x[:,4]
    x[:,5:]=rng.normal(LD,.1,(n,2))
    return x


def proposal(mode):
    # Coordinates are time, period, log approximate size or light,
    # impact fraction (log chord penetration for grazing), log density, LD.
    mu=np.array([0,0,np.log([.032,.05,.002][mode]),[.5,-1.,-1.][mode],
                 np.log([2.,.45,5.][mode]),*LD])
    sd=np.array([12,3,.35 if mode!=2 else .65,.4 if not mode else 1.4,1.9,.1,.1])
    return [(1.,mu,np.diag(sd**2))]


def logkernel(x,mu,C,nu):
    z=(x-mu)@np.linalg.inv(np.linalg.cholesky(C)).T
    q=(z*z).sum(1)
    det=np.linalg.slogdet(C)[1]
    d=len(mu)
    if not nu:
        return -.5*(det+d*np.log(2*np.pi)+q)
    const=gammaln(.5*(nu+d))-gammaln(.5*nu)-.5*(det+d*np.log(nu*np.pi))
    return const-.5*(nu+d)*np.log1p(q/nu)


def adapt(rng,x,lw,mode):
    # Balance the log and linear density posteriors when training proposals.
    alt=lw+x[:,4]
    weight=.5*(np.exp(lw-logsumexp(lw))+np.exp(alt-logsumexp(alt)))
    z=x[rng.choice(len(x),12000,p=weight)]
    z=z[z[:,3].argsort()]
    floor=np.diag(np.array([1.,.2,.03,.028 if not mode else .055,.06,.02,.02])**2)
    mix=[(.1,u.mean(0),np.cov(u.T)+floor) for u in np.array_split(z,10)]
    for _ in range(10):
        logq=np.stack([np.log(w)+logkernel(z,m,c,0) for w,m,c in mix])
        prob=np.exp(logq-logsumexp(logq,axis=0))
        mix=[]
        for r in prob:
            w=r/r.sum()
            m=w@z
            c=((z-m).T*w)@(z-m)+floor
            mix.append((r.mean(),m,c))
    return mix


def sample(rng,n,mix,mode,p,scale,args,frac=.08):
    groups=rng.multinomial(n,[frac]+[(1-frac)*w for w,_,_ in mix])
    chunks=[generate(rng,groups[0],mode)]
    nu=8
    for size,(_,mu,c) in zip(groups[1:],mix):
        u=rng.multivariate_normal(np.zeros(7),c,size)
        chunks.append(mu+u/np.sqrt(rng.chisquare(nu,(size,1))/nu))
    x=np.concatenate(chunks)
    base=logbase(x,mode)
    lp=prior(x,mode,base)
    ok=np.isfinite(lp)
    x=x[ok]
    q=np.log(frac)+base[ok]
    for w,m,c in mix:
        q=np.logaddexp(q,np.log(w*(1-frac))+logkernel(x,m,c,nu))
    ll=calc(x,mode,p,scale,args)
    return x,ll,lp[ok]+ll-q


def optimize(x,ll,mode,p,scale,args):
    # Maximum likelihood and maximum with Gaussian intensity penalty.
    def objective(z,reg):
        y=z[None,:]
        if not np.isfinite(prior(y,mode,logbase(y,mode))[0]):
            return 1.e15
        return -calc(y,mode,p,scale,args)[0]+reg*.5*sum(((z[5:]-LD)/.1)**2)
    fits=[]
    for reg in (0,1):
        order=ll-.5*reg*(((x[:,5:]-LD)/.1)**2).sum(1)
        idx=order.argsort()[-8:]
        best=min([minimize(objective,x[i],args=(reg,),method='Nelder-Mead',
                           options=dict(maxiter=1200,xatol=2.e-5,fatol=1.e-7)) for i in idx],key=lambda r:r.fun)
        fits.append(best.x)
    return np.array(fits)


def setup(rows,spec,injection=False):
    epoch,p=spec['discovery_epoch_btjd'],spec['discovery_period_d']
    c=spec['controls']
    shift=.43*p if injection else 0.
    w=collect(rows,epoch,p,c['half_window_h'],c['degree'],shift,True)
    if injection:
        from windows import residual
        from occult import STEP
        pars=unpack(np.array([0.,0.,np.log(.035),.45/(1-.035),np.log(6),*LD]),0,p)
        vals=profile(*pars)
        w['y']-=np.interp(abs(w['x'])/STEP,np.arange(len(vals)),vals,right=0.)
        w['resid']=residual(w,w['y']/w['sigma'])
    return w,p,c['all']['scale']


def run(path,tag,prefix=""):
    global SPAN
    SPAN=2. if prefix else 1.
    mode=MODES.index(tag) if tag!='inject' else 0
    spec=json.loads(Path('controls.json').read_text())
    w,p,scale=setup(read(path),spec,tag=='inject')
    args=arguments(w)
    result=[]
    # Two independent adaptations. Use only their fresh final draws.
    n=65536 if prefix else 32768
    for rep in range(2):
        rng=np.random.default_rng(SEED+mode+rep*10+100*(tag=='inject'))
        mix=proposal(mode)
        for j in range(3+bool(prefix)):
            size=[16384,16384,32768,n][j] if prefix else [16384,16384,n][j]
            x,ll,lw=sample(rng,size,mix,mode,p,scale,args,.25 if not j else .08)
            print(tag,rep,j,'max dchi2',2*ll.max(), 'logZ',logsumexp(lw)-np.log(size),
                  'ESS',np.exp(2*logsumexp(lw)-logsumexp(2*lw)),flush=True)
            if j<2+bool(prefix):
                mix=adapt(rng,x,lw,mode)
            else:
                result.append((x,ll,lw,np.full(len(x),rep)))
    x,ll,lw,rep=map(np.concatenate,zip(*result))
    opt=optimize(x,ll,mode,p,scale,args)
    np.savez(prefix+tag+'.npz',x=x,ll=ll,lw=lw,rep=rep,n=n,opt=opt)
    print(tag,opt,flush=True)


if __name__=='__main__':
    run(*sys.argv[1:])

