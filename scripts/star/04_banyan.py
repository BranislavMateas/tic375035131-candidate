"""BANYAN Sigma membership for TIC 375035131 (Gaia DR3 astrometry, no RV), with (a) the default package models
(Gagne et al. 2026 MOCAdb models) and (b) the original Gagne et al. 2018 models (as_bsigma_paper). Also runs the
comoving Gaia DR3 5478220654222534016 (46' away) with and without its Gaia RV."""
import sys, os, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from astropy.table import Table
import banyan_sigma
from banyan_sigma import membership_probability
OUT = sys.argv[1]
D = os.path.dirname(banyan_sigma.__file__) + '/data/'
g = pd.read_csv(f'{OUT}/raw/gaia_target.csv').iloc[0]
cm = pd.read_csv(f'{OUT}/raw/gaia_comoving_1deg.csv')
def star(r, rv=None, erv=None):
    d = dict(RA=[r.ra], DEC=[r.dec], PMRA=[r.pmra], PMDEC=[r.pmdec], EPMRA=[r.pmra_error if 'pmra_error' in r else 0.03],
             EPMDEC=[r.pmdec_error if 'pmdec_error' in r else 0.03], PLX=[r.parallax], EPLX=[r.parallax_error])
    if rv is not None: d.update(RV=[rv], ERV=[erv])
    return pd.DataFrame(d)
models = {'MOCAdb2026(default)': Table.read(D + 'banyan_sigma_parameters.fits'),
          'Gagne2018(original)': Table.read(D + 'as_bsigma_paper/banyan_sigma_parameters.fits')}
res = {}
def run(label, df, use_rv):
    for mname, mod in models.items():
        o = membership_probability(stars_data=df, use_plx=True, use_rv=use_rv, custom_models=mod.copy())
        res[(label, mname)] = o
        p = o['ALL']; best = o['BEST_HYP'].iloc[0] if 'BEST_HYP' in o else None
        lvl0 = sorted(set(c[0] for c in o.columns))
        hyps = [h for h in lvl0 if h not in ('ALL', 'BEST_HYP', 'YA_PROB', 'LIST_PROB_YAS', 'Metrics', 'METRICS')]
        rows = []
        for h in hyps:
            try:
                pr = float(o['ALL'][h].iloc[0])
            except Exception:
                continue
            rows.append((h, pr, float(o[h]['RV_OPT'].iloc[0]), float(o[h]['ERV_OPT'].iloc[0]), float(o[h]['D_OPT'].iloc[0]),
                         float(o[h]['ED_OPT'].iloc[0]), float(o[h]['XYZUVW'].iloc[0][3]) if 'XYZUVW' in o[h] else np.nan))
        t = pd.DataFrame(rows, columns=['hyp', 'prob', 'rv_opt', 'erv_opt', 'd_opt', 'ed_opt', 'U_opt']).sort_values('prob', ascending=False)
        print(f'\n=== {label} | models: {mname} | best: {best} | YA_PROB: {o["YA_PROB"].iloc[0] if "YA_PROB" in o else "n/a"}')
        print(t[t.prob > 1e-3].to_string(index=False, float_format=lambda v: f'{v:.4g}'))
        t.to_csv(f'{OUT}/banyan_{label}_{mname.split("(")[0]}.csv', index=False)
run('target_noRV', star(g), False)
c = cm[cm.source_id == 5478220654222534016].iloc[0]
cs = pd.read_csv(f'{OUT}/raw/gaia_comoving_full.csv').iloc[0] if os.path.exists(f'{OUT}/raw/gaia_comoving_full.csv') else None
if cs is not None:
    run('comover_noRV', star(cs), False)
    run('comover_withRV', star(cs, cs.radial_velocity, cs.radial_velocity_error), True)
pd.to_pickle({str(k): v for k, v in res.items()}, f'{OUT}/raw/banyan_raw.pkl')
