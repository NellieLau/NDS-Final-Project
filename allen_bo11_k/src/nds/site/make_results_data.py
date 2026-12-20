"""Collect A/B/C experiment results into JSON blobs for the two site pages.
Usage: python -I make_results_data.py  (run from repo root)"""
import json
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

R = 'results/'
out = {}
# ---- A: merged plan
s1 = pd.read_csv(R + 'exp_merged/sq1.csv')
out['sq1'] = {'cos': s1['cos'].round(3).tolist(), 'null': s1['null_mean'].round(3).tolist()}
s2 = pd.read_csv(R + 'exp_merged/sq2.csv')
out['sq2'] = [[round(r.orig_q * 1e3, 3), round(r.norm_q * 1e3, 3),
               None if pd.isna(r.stationary_q) else round(r.stationary_q * 1e3, 3)] for r in s2.itertuples()]
summ = json.load(open(R + 'exp_merged/summary.json'))
out['modes'] = {k: summ['sq3_modes'][k] for k in ['top1', 'top3', 'top5', 'top10']}
p3 = pd.read_csv(R + 'exp_merged/sq3_par.csv')
areas = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'VISpm', 'VISam', 'LP']
lab = {'LGd': 'LGd', 'VISp': 'V1', 'VISl': 'LM', 'VISrl': 'RL', 'VISal': 'AL', 'VISpm': 'PM', 'VISam': 'AM', 'LP': 'LP'}
out['par'] = []
for a in areas:
    v = p3[(p3.area == a) & (p3.ver == 'norm')].rel_diff * 1e3
    st = summ['sq3_par']['norm_' + a]
    out['par'].append({'a': lab[a], 'vals': v.round(3).tolist(), 'med': round(v.median(), 3),
                       'pos': st['pos'], 'n': st['n'], 'p': st['wilcoxon_p']})
# ---- baseline q per area (pooled metric, all mice N>=30)
b0 = pd.read_csv(R + 'saturation/per_area_session.csv')
b0 = b0[b0.N >= 30]
out['base'] = [{'a': lab[a], 'n': int((b0.area == a).sum()), 'pos': int((b0[b0.area == a].q > 0).sum()),
                'med': round(b0[b0.area == a].q.median() * 1e3, 3),
                'vals': (b0[b0.area == a].q * 1e3).round(3).tolist()} for a in areas]
out['dA'] = {'norm': ((s2.norm_q - s2.orig_q) * 1e3).round(3).tolist(),
             'stat': ((s2.stationary_q - s2.orig_q) * 1e3).dropna().round(3).tolist()}
# ---- B: original plan
b = pd.read_csv(R + 'exp_original/per_area_session_version.csv')
t1 = pd.read_csv(R + 'exp_original/sq1_per_area.csv').set_index('area')
out['B'] = []
for a in areas:
    raw = b[(b.area == a) & (b.version == 'raw')].set_index('session')
    spd = b[(b.area == a) & (b.version == 'speed_regressed')].set_index('session').reindex(raw.index)
    out['B'].append({'a': lab[a], 'slope': (raw.slope * 1e3).round(3).tolist(), 'med': round(raw.slope.median() * 1e3, 3),
                     'pos': t1.loc[a, 'slope_pos'], 'pw': t1.loc[a, 'p_w'],
                     'icpt': round(raw.intercept.median(), 3), 'icpt_spd': round(spd.intercept.median(), 3),
                     'slope_spd': round(spd.slope.median() * 1e3, 3)})
# ---- C: factors (main set, V1)
e = pd.read_csv(R + 'exp_factors/per_mouse_effects.csv')
out['C'] = []
for setname, f, name in [(None, 'gain', '÷ ĝ (division)'), (None, 'gainreg', 'ĝ regression'), (None, 'speed', 'speed regression'),
                         (None, 'drift', 'slow drift'), ('pupil', 'pupil', 'pupil regression'), ('lgd', 'lgd', 'LGd input regression')]:
    x = e[(e.factor == f) & (e.set.isna() if setname is None else e.set == setname)]
    out['C'].append({'f': name, 'vals': (x.total * 1e3).round(3).tolist(), 'med': round(x.total.median() * 1e3, 3),
                     'null': round(x.null.median() * 1e3, 3), 'n': len(x), 'p': float(wilcoxon(x.total).pvalue)})
json.dump(out, open('src/nds/site/results_abc.json', 'w'), allow_nan=False)
print({k: (len(v) if hasattr(v, '__len__') else v) for k, v in out.items()})
print(out['base']); print([(c['f'], c['med'], c['n'], c['p']) for c in out['C']])
print([(x['a'], x['med'], x['pos'], x['icpt'], x['icpt_spd'], x['slope_spd']) for x in out['B']])
