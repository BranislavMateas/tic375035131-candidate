"""Retrospective unmasked test in the nine S87-98 SPOC two-minute light curves.

Use --bls for the discovery FFI period, epoch and duration, or supply all
three values explicitly. Each trial uses the same unmasked residuals.
The random periods exclude a 2% interval around P, 0.8P, 1.25P and integer
and half-integer multiples of 0.928 d. Ranks use the plus-one convention.
A second set of controls keeps the period and shifts only the phase (0.12-0.88 without 0.45-0.55, as in Table 2).
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from wotan import flatten

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('ddir', type=Path)
parser.add_argument('out', type=Path)
parser.add_argument('P', type=float, nargs='?')
parser.add_argument('T0', type=float, nargs='?')
parser.add_argument('T14h', type=float, nargs='?')
parser.add_argument('method', nargs='?', choices=['pw_bw03', 'pw_bw05', 'bw05'], default='pw_bw03')
parser.add_argument('--bls', action='store_true')
parser.add_argument('--drop', type=int, metavar='SECTOR', help='leave out one sector')
parser.add_argument('--filter', choices=['pw_bw03', 'pw_bw05', 'bw05'], help='detrending to use with --bls')
args = parser.parse_args()
method = args.filter or args.method
P, T0, T14h = args.P, args.T0, args.T14h
if args.bls:
    if any(v is not None for v in (P, T0, T14h)):
        parser.error('--bls reads all timing values from the search archive')
    table = Path(__file__).resolve().parents[2] / 'data/search/funnel_cands_with_flags.csv'
    with table.open() as fh:
        row, = (r for r in csv.DictReader(fh) if r['tic'] == '375035131' and r['it'] == '0')
    P, T0, T14h = (float(row[key]) for key in ('P', 't0', 'dur_h'))
elif None in (P, T0, T14h):
    parser.error('specify --bls or P T0 T14h')
if not np.isfinite([P, T0, T14h]).all() or P <= 0 or not 0 < T14h < 24 * P:
    parser.error('expected finite timing values, positive period and duration shorter than a period')
args.out.mkdir(parents=True, exist_ok=True)
T14=T14h/24; Prot=0.928
def prewhiten(t,r,maxit=5,thr=0.03):          # as in the search pipeline (search.py)
    for it in range(maxit):
        fr,pw=LombScargle(t,r).autopower(minimum_frequency=0.5,maximum_frequency=20,samples_per_peak=5)
        i=np.argmax(pw)
        if pw[i]<thr: break
        X=[np.ones_like(t)]
        for h in (1,2,3): X+=[np.sin(2*np.pi*h*fr[i]*t),np.cos(2*np.pi*h*fr[i]*t)]
        X=np.array(X).T; c,*_=np.linalg.lstsq(X,r,rcond=None); r=r-X@c+c[0]
    return r
T=[];F=[];W=[]
sectors = [s for s in (87, 89, 90, 93, 94, 95, 96, 97, 98) if s != args.drop]
seen = set()
for fn in sorted(args.ddir.glob('*0000000375035131*lc.fits')):
    with fits.open(fn) as h:
        sec = h[0].header['SECTOR']
        if sec not in sectors:
            continue
        if int(h[0].header['TICID']) != 375035131:
            raise ValueError(f'Unexpected target in {fn}')
        if sec in seen:
            raise ValueError(f'Duplicate SPOC input for sector {sec}')
        seen.add(sec)
        x = h[1].data
        m = (x['QUALITY'] == 0) & np.isfinite(x['PDCSAP_FLUX']) & np.isfinite(x['TIME'])
        t = np.array(x['TIME'][m], float)
        f = np.array(x['PDCSAP_FLUX'][m], float)
        f /= np.median(f)
    if method.startswith('pw_'):
        r=prewhiten(t,f-1)+1; r=flatten(t,r,method='biweight',window_length=0.3 if method=='pw_bw03' else 0.5,break_tolerance=0.4)-1
    else:
        r=flatten(t,f,method='biweight',window_length=0.5,break_tolerance=0.4)-1
    ok=np.isfinite(r); mad=1.4826*np.median(np.abs(r[ok])); ok&=np.abs(r)<5*mad
    T.append(t[ok]);F.append(r[ok]);W.append(np.full(ok.sum(),1/mad**2))
if seen != set(sectors):
    raise ValueError(f'Missing SPOC sectors: {sorted(set(sectors) - seen)}')
t=np.concatenate(T);f=np.concatenate(F);w=np.concatenate(W); wf=w*f
def depth(P_,T0_):
    m=np.abs(((t-T0_+P_/2)%P_)-P_/2)<0.4*T14
    return -wf[m].sum()/w[m].sum(), 1/np.sqrt(w[m].sum()), m.sum()
d,e,n=depth(P,T0)
rng=np.random.default_rng(42); N=20000; nul=[]; nsn=[]
bad=[P,0.8*P,1.25*P]+[Prot*k/2 for k in range(1,25)]
while len(nul)<N:
    Pp=rng.uniform(3,5)
    if any(abs(Pp/b-1)<0.02 for b in bad): continue
    a,b_,_=depth(Pp,rng.uniform(t.min(),t.min()+Pp)); nul.append(a); nsn.append(a/b_)
nul=np.array(nul); nsn=np.array(nsn); k=int(np.sum(nul>=d)); ks=int(np.sum(nsn>=d/e))
res=dict(method=method, timing='discovery_bls' if args.bls else 'supplied',
         P_days=P, T0_btjd=T0, duration_h=T14h, sectors=sectors, seed=42,
         n_points=int(len(t)),depth_ppm=d*1e6,white_err_ppm=e*1e6,n_in=int(n),
         null_n=N,null_mean_ppm=float(nul.mean()*1e6),null_std_ppm=float(nul.std()*1e6),null_max_ppm=float(nul.max()*1e6),
         sigma_emp=float((d-nul.mean())/nul.std()),n_null_ge_obs=k,p_emp=(k+1)/(N+1),
         snr_obs=float(d/e),snr_null_mean=float(nsn.mean()),snr_null_std=float(nsn.std()),n_null_snr_ge_obs=ks,p_emp_snr=(ks+1)/(N+1),
         sigma_emp_snr=float((d/e-nsn.mean())/nsn.std()),
         null_quantiles_ppm={q:float(np.quantile(nul,q)*1e6) for q in (0.5,0.9,0.99,0.999,0.9999)})
off=np.linspace(0.12,0.88,600); off=off[np.abs(off-0.5)>=0.05]; nph=np.array([depth(P,T0+o*P)[0] for o in off])
res['phase_only']=dict(n=len(off),null_mean_ppm=float(nph.mean()*1e6),null_std_ppm=float(nph.std()*1e6),null_max_ppm=float(nph.max()*1e6),
                       sigma_emp=float((d-nph.mean())/nph.std()),n_null_ge_obs=int((nph>=d).sum()))
suffix = ('_bls' if args.bls else '') + (f'_without_s{args.drop}' if args.drop else '')
with (args.out / f'oos_random_ephem_{method}{suffix}.json').open('w') as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
