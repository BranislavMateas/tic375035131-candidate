import warnings; warnings.filterwarnings("ignore")
import sys,os,json,numpy as np
sys.path.insert(0,os.path.dirname(__file__)); import search
from wotan import flatten
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

def wmean(x,w):
    return (np.sum(x*w)/np.sum(w), 1/np.sqrt(np.sum(w))) if len(x) else (np.nan,np.nan)

def vet(fn,P,t0,dur_h,R,M,png=None,title=''):
    t,f,s,win=search.prep(fn,R,M)
    z=np.load(fn); tz=z['t']
    dur=dur_h/24
    # noise per sector
    w=np.zeros_like(f)
    for sec in np.unique(s):
        m=s==sec; w[m]=1/max(1.4826*np.median(np.abs(f[m]-np.median(f[m]))),1e-6)**2
    ph=((t-t0+P/2)%P)-P/2; ep=np.round((t-t0)/P).astype(int)
    inn=np.abs(ph)<dur/2*0.8
    oot=(np.abs(ph)>dur)&(np.abs(ph)<4*dur)
    d,de=wmean(-f[inn],w[inn])
    # odd/even
    odd=inn&(ep%2==1); even=inn&(ep%2==0)
    do,doe=wmean(-f[odd],w[odd]); dv,dve=wmean(-f[even],w[even])
    oe_sig=abs(do-dv)/np.hypot(doe,dve) if np.isfinite(do) and np.isfinite(dv) else np.nan
    # secondary at phase 0.5 (circular)
    ph2=((t-t0)%P)/P-0.5
    sec_in=np.abs(ph2*P)<dur/2*0.8
    ds,dse=wmean(-f[sec_in],w[sec_in])
    # per-transit
    evs=[]
    for e in np.unique(ep[inn]):
        m=inn&(ep==e); dd,ddE=wmean(-f[m],w[m]); evs.append((e,t0+e*P,dd,dd/ddE,m.sum()))
    evs=np.array(evs) if evs else np.zeros((0,5))
    snr_tot=d/de
    # fraction of total SNR^2 from strongest single event
    if len(evs):
        s2=np.clip(evs[:,3],0,None)**2; maxfrac=float(s2.max()/max(s2.sum(),1e-9))
        neg=int(np.sum(evs[:,3]<0)); chi=float(np.sum(((evs[:,2]-d)/(evs[:,2]/np.where(evs[:,3]!=0,evs[:,3],1)))**2)/max(len(evs)-1,1))
    else: maxfrac=np.nan; neg=0; chi=np.nan
    # centroid shift: use binned centroids, local detrend by sector median-filter
    tz=z['t']; c1=z['c1'].astype(float); c2=z['c2'].astype(float); sz=z['s']
    cs=[]
    for c in (c1,c2):
        r=np.zeros_like(c)
        for sec in np.unique(sz):
            m=sz==sec
            tr=flatten(tz[m],c[m]+1000,method='median',window_length=max(0.5,6*dur),break_tolerance=0.4,return_trend=True)[1]
            r[m]=c[m]+1000-tr
        phz=((tz-t0+P/2)%P)-P/2; i_=np.abs(phz)<dur/2*0.8; o_=(np.abs(phz)>dur)&(np.abs(phz)<4*dur)
        ok=np.isfinite(r)
        a=r[i_&ok]; b=r[o_&ok]
        sh=np.mean(a)-np.mean(b) if len(a)>3 and len(b)>3 else np.nan
        err=np.sqrt(np.var(a)/max(len(a),1)+np.var(b)/max(len(b),1)) if len(b)>3 and len(a)>3 else np.nan
        cs.append((sh,err))
    cen_sig=float(np.nan_to_num(np.hypot(cs[0][0]/cs[0][1],cs[1][0]/cs[1][1])))
    cen_shift_px=float(np.hypot(cs[0][0],cs[1][0]))
    rp=np.sqrt(max(d,0))*R*109.1
    # expected max duration for circular orbit around this star
    tdmax=search.tdur(P,R,M)*24
    res=dict(P=P,t0=t0,dur_h=dur_h,depth_ppm=d*1e6,depth_err=de*1e6,snr=snr_tot,odd=do*1e6,even=dv*1e6,oe_sig=oe_sig,
             sec_depth=ds*1e6,sec_sig=ds/dse,ntr=len(evs),maxfrac=maxfrac,neg_events=neg,chi_red=chi,
             cen_sig=cen_sig,cen_shift_px=cen_shift_px,rp_earth=rp,tdur_central_h=tdmax,dur_ratio=dur_h/tdmax)
    if png:
        fig,ax=plt.subplots(2,3,figsize=(16,8))
        a=ax[0,0]; m=np.abs(ph)<3*dur+0.1
        a.plot(ph[m]*24,f[m]*1e6,',',color='0.6')
        bins=np.linspace(-(3*dur+0.1)*24,(3*dur+0.1)*24,80); idx=np.digitize(ph[m]*24,bins)
        bx=[np.mean(ph[m][idx==k])*24 for k in range(1,len(bins)) if np.sum(idx==k)>3]
        by=[np.average(f[m][idx==k],weights=w[m][idx==k])*1e6 for k in range(1,len(bins)) if np.sum(idx==k)>3]
        a.plot(bx,by,'o-',color='C3',ms=3); a.set_title(f'fold P={P:.5f} d  depth={d*1e6:.0f}±{de*1e6:.0f} ppm  Rp~{rp:.2f} Re'); a.set_xlabel('hours'); a.set_ylim(-4*d*1e6-500,3*d*1e6+500)
        a=ax[0,1]
        for lab,mm,col in (('odd',ep%2==1,'C0'),('even',ep%2==0,'C1')):
            q=m&mm; idx=np.digitize(ph[q]*24,bins)
            bx=[np.mean(ph[q][idx==k])*24 for k in range(1,len(bins)) if np.sum(idx==k)>3]
            by=[np.average(f[q][idx==k],weights=w[q][idx==k])*1e6 for k in range(1,len(bins)) if np.sum(idx==k)>3]
            a.plot(bx,by,'o-',color=col,ms=3,label=lab)
        a.legend(); a.set_title(f'odd {do*1e6:.0f} / even {dv*1e6:.0f} ppm ({oe_sig:.1f} sig)')
        a=ax[0,2]; phs=((t-t0)%P)/P
        k=np.argsort(phs); 
        nb_=200; idx=(phs*nb_).astype(int); 
        by=np.array([np.average(f[idx==k_],weights=w[idx==k_]) if np.sum(idx==k_)>0 else np.nan for k_ in range(nb_)])
        a.plot(np.arange(nb_)/nb_,by*1e6,'.-'); a.set_title(f'full phase; secondary {ds*1e6:.0f} ppm ({ds/dse:.1f} sig)'); a.set_xlabel('phase')
        a=ax[1,0]
        if len(evs): a.errorbar(evs[:,1],evs[:,2]*1e6,yerr=evs[:,2]/np.where(evs[:,3]!=0,evs[:,3],1)*1e6,fmt='o'); a.axhline(d*1e6,color='C3')
        a.set_title(f'per-transit depths (n={len(evs)}, max SNR^2 frac {maxfrac:.2f})'); a.set_xlabel('BTJD')
        a=ax[1,1]; a.plot(t,f*1e6,',',color='0.5'); 
        for e in evs[:,1] if len(evs) else []: a.axvline(e,color='C3',alpha=0.3,lw=0.8)
        a.set_title('detrended LC'); a.set_ylim(-6*max(d,1e-4)*1e6,4*max(d,1e-4)*1e6)
        a=ax[1,2]; a.axis('off')
        a.text(0,1,title+'\n'+'\n'.join(f'{k}: {v:.4g}' if isinstance(v,float) else f'{k}: {v}' for k,v in res.items()),va='top',family='monospace',fontsize=8)
        plt.tight_layout(); plt.savefig(png,dpi=80); plt.close()
    return res

if __name__=='__main__':
    fn,P,t0,dur,R,M,png=sys.argv[1],*map(float,sys.argv[2:7]),sys.argv[7]
    print(json.dumps(vet(fn,P,t0,dur,R,M,png),indent=0))
