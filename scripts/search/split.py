"""Split-data ("pseudo out-of-sample") test.
1) Blind search.run() on the FFI light curve truncated to sectors <= SMAX (the 'training' half).
2) Refine P, T0 on the same training data only (fine grid around the BLS peak, box of the BLS duration).
3) The held-out sectors (> SMAX, any data set) are then tested at this fixed ephemeris with subset.py.
Usage: python split.py TIC SMAX OUTDIR"""
import warnings; warnings.filterwarnings("ignore")
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); import search
tic, smax, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; os.makedirs(out, exist_ok=True)
A = '/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis'
d = pd.read_csv(f'{A}/data/tic_sel.csv', index_col=0).loc[tic]; R, M = float(d.rad), float(d['mass'])
z = np.load(f'{A}/data/lc_ffi/{tic}.npz'); m = z['s'] <= smax
fn = f'{out}/{tic}_S{smax}.npz'; np.savez(fn, **{k: z[k][m] for k in z.files})
print('training sectors:', np.unique(z['s'][m]).tolist(), 'held-out FFI sectors:', np.unique(z['s'][~m]).tolist(), flush=True)
res = search.run(fn, R, M)
print(json.dumps(res['peaks'], indent=0), flush=True)
pk = res['peaks'][0]
# refinement on training data only (10-min detrended data as in vet.py)
t, f, s, win = search.prep(fn, R, M)
w = np.zeros_like(f)
for sec in np.unique(s):
    mm = s == sec; w[mm] = 1/max(1.4826*np.median(np.abs(f[mm]-np.median(f[mm]))), 1e-6)**2
dur = pk['dur_h']/24; T = t.max()-t.min()
dP = pk['P']*search.tdur(pk['P'], R, M)/(1.6*T)
best = (-1, None, None)
for P in np.linspace(pk['P']-3*dP, pk['P']+3*dP, 241):
    for t0 in np.arange(pk['t0']-0.06, pk['t0']+0.06, 1/1440*2):
        mm = np.abs(((t-t0+P/2) % P)-P/2) < dur/2
        snr = -np.sum(f[mm]*w[mm])/np.sqrt(np.sum(w[mm]))
        if snr > best[0]: best = (snr, P, t0)
snr, P, t0 = best
# move T0 to the middle of the training baseline and estimate errors by bootstrap over transits is overkill here;
# report the grid result and the epoch-propagated uncertainty from a crude half-width-at-SNR-1-drop criterion
Ps = np.linspace(P-3*dP, P+3*dP, 241); prof = []
for PP in Ps:
    mm = np.abs(((t-t0+PP/2) % PP)-PP/2) < dur/2; prof.append(-np.sum(f[mm]*w[mm])/np.sqrt(np.sum(w[mm])))
prof = np.array(prof); okP = Ps[prof >= snr-1]
out_d = dict(tic=tic, smax=smax, R=R, M=M, blind_peaks=res['peaks'], refined=dict(P=P, t0=t0, snr=snr, dur_h=pk['dur_h'],
             P_range_dSNR1=[float(okP.min()), float(okP.max())]))
print('refined on training data: P=%.6f T0=%.4f SNR=%.2f  P range (SNR-1): %.6f-%.6f' % (P, t0, snr, okP.min(), okP.max()))
json.dump(out_d, open(f'{out}/split_{tic}_S{smax}.json', 'w'), indent=1, default=float)
