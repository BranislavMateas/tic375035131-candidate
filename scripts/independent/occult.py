"""Quadratic radial intensity, exact circular motion and nuisance projection."""
import numpy as np
from numba import njit
from scipy.integrate import quad

G=6.67430e-8  # cgs
STEP=0.25     # min
EXPOSURE=2.   # min
NAVG=int(EXPOSURE/STEP)
# Map partial annuli onto an angle interval to smooth both tangencies.
_x,_w=np.polynomial.legendre.leggauss(16)
R=.5*(1+np.sin(.5*np.pi*_x))
W=_w*.25*np.pi*np.cos(.5*np.pi*_x)


@njit(cache=True)
def loss(z,k,u,v):
    if z>=1+k:
        return 0.
    c0,c1,c2=1-u-v,u+2*v,-v
    f=0.
    if z<k:
        s=(k-z)**2
        f=c0*s+(2/3)*c1*(1-(1-s)**1.5)+c2*s*(1-.5*s)
        if z==0.:
            return f/(1-u/3-v/6)
    lo=abs(z-k)
    dr=min(z+k,1.)-lo
    for j in range(len(R)):
        r=lo+dr*R[j]
        mu=np.sqrt(max(0.,1-r*r))
        c=(r*r+z*z-k*k)/(2*r*z)
        f+=(2/np.pi)*dr*W[j]*r*np.arccos(min(1.,max(-1.,c)))*(c0+mu*(c1+mu*c2))
    return f/(1-u/3-v/6)


@njit(cache=True)
def profile(k,b,u,v,t14,p,light):
    # p in days, t14 in minutes. Trapezoid average each two-minute cadence.
    omega=np.pi*2/(p*1440)
    coeff=((1+k)**2-b*b)/np.sin(omega*t14*.5)**2
    n=int(.5*t14/STEP)+NAVG+5
    inst=np.zeros(n+NAVG)
    for i in range(len(inst)):
        z=np.sqrt(b*b+coeff*np.sin((i-NAVG//2)*STEP*omega)**2)
        inst[i]=light*1.e6*loss(z,k,u,v)
    vals=np.empty(n)
    for j in range(n):
        vals[j]=(inst[j:j+NAVG].sum()+.5*(inst[j+NAVG]-inst[j]))/NAVG
    return vals


@njit(cache=True)
def evaluate(vals,dt,dp,x,epoch,inv,bounds,q,rot,resid,season,which=-1):
    # dt in min, dp in s.  Profile residual inner products after projection.
    norm,dot=0.,0.
    qr=np.zeros(len(rot))
    qp=np.empty(q.shape[1])
    for j in range(len(bounds)-1):
        a,b=bounds[j],bounds[j+1]
        s=season[a]
        if which>=0 and s!=which:
            continue
        off=dt+dp*epoch[a]/60.
        qp[:]=0.
        for i in range(a,b):
            t=abs(x[i]-off)/STEP
            m=int(t)
            if m+1>=len(vals):
                continue
            f=(vals[m]+(t-m)*(vals[m+1]-vals[m]))*inv[i]
            dot-=f*resid[i]
            norm+=f*f
            for h in range(len(qp)):
                qp[h]+=q[i,h]*f
            for h in range(6*s,6*s+6):
                qr[h]+=rot[h,i]*f
        norm-=qp@qp
    return dot,norm-qr@qr


def arguments(w):
    return (w['x'],w['n'],1/w['sigma'],w['bounds'],w['q'],w['rot'],
            w['resid'],w['season'])


def validate():
    def overlap(z,k):
        if z<=1-k:
            return k*k
        if z>=1+k:
            return 0.
        a=np.arccos(np.clip((z*z+k*k-1)/(2*z*k),-1,1))
        b=np.arccos(np.clip((z*z+1-k*k)/(2*z),-1,1))
        return (a*k*k+b-z*np.sin(b))/np.pi

    def integral(z,k,u,v):
        def integrand(r):
            theta=np.arccos(np.clip((r*r+z*z-k*k)/(2*r*z),-1,1)) if z else np.pi*(r<k)
            d=1-np.sqrt(1-r*r)
            return 2*r*(1-u*d-v*d*d)*theta/np.pi/(1-u/3-v/6)
        return quad(integrand,0,1,points=[abs(k-z),k+z],epsabs=2.e-12,epsrel=1.e-11)[0]

    err0,err1=[],[]
    for k in (.035,.25,1.):
        for z in np.linspace(0,1+k,101):
            err0.append(abs(overlap(z,k)-loss(z,k,0.,0.)))
            err1.append(abs(integral(z,k,.145,.486)-loss(z,k,.145,.486)))
    return dict(uniform_max_err_ppm=max(err0)*1.e6,limb_max_err_ppm=max(err1)*1.e6)


if __name__=='__main__':
    print(validate())

