"""Noise-gain scaling exponent on real V1 (no saturation computed): subcorr.alpha_est on Plan C inputs, Plan C fold
+ 4 extra stratified folds; also on data with g_hat shuffled within condition (null)."""
import sys, json
import numpy as np
sys.path.insert(0, 'src/exp_factors'); sys.path.insert(0, 'src/prof')
from common import halves
from repro_c import plan_c_inputs
from subcorr import alpha_est
out = {}
for sid in open('results/exp_factors/v1_sessions.txt').read().split():
    P = plan_c_inputs(sid); rs = np.random.default_rng([int(sid), 5])
    folds = [P['fold']] + [halves(P['cond'], rs) for _ in range(4)]
    a = [alpha_est(P['Y'], P['cond'], P['g'], f) for f in folds]
    perm = np.arange(len(P['g']))
    for c in np.unique(P['cond']):
        ix = np.flatnonzero(P['cond'] == c); perm[ix] = rs.permutation(ix)
    a0 = [alpha_est(P['Y'], P['cond'], P['g'][perm], f) for f in folds[:2]]
    out[sid] = dict(alpha=float(np.mean(a)), alpha_null=float(np.mean(a0)))
json.dump(out, open('results/prof/mk/alpha_real.json', 'w'))
v = np.array([o['alpha'] for o in out.values()]); v0 = np.array([o['alpha_null'] for o in out.values()])
print('real alpha median %.2f IQR [%.2f, %.2f]; shuffled-g null median %.2f' % (np.median(v), *np.percentile(v, [25, 75]), np.median(v0)))
