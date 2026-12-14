"""Real V1: Plan C q and I(N) for orig / div / reg / neuron-specific multiplicative correction (mk), with Plan C's exact
inputs (repro_c.plan_c_inputs: same Y, 400 orderings, fold, g_hat). mk = mkcorr.mk_correct cross-fitted on Plan C's fold.
Primary stability rule floor5 (fixed before saturation was computed); sensitivity floor (0.1) and skip.
Fold uncertainty: 10 extra stratified folds (same for reg and mk). Usage: python -I src/prof/mk_real.py <sid>"""
import sys, json
import numpy as np
sys.path.insert(0, 'src/exp_factors'); sys.path.insert(0, 'src/prof')
from common import residuals, halves, cv_ols_remove, stats, curves, fit_q
from repro_c import plan_c_inputs
from mkcorr import mk_correct

sid = sys.argv[1]
P = plan_c_inputs(sid)
Y, cond, g, fold, perms = P['Y'], P['cond'], P['g'], P['fold'], P['perms']
R, M = residuals(Y, cond)
curve = lambda Z: curves(*stats(Z, P['di'], cond, P['n_ori'], P['n_tf']), perms)
mk, dg = mk_correct(Y, cond, g, fold, 'floor5')
V = dict(orig=Y, div=Y / g[:, None], reg=M + cv_ols_remove(R, g, cond, fold), mk=mk,
         mk_floor01=mk_correct(Y, cond, g, fold, 'floor')[0], mk_skip=mk_correct(Y, cond, g, fold, 'skip')[0])
C = {a: curve(Z) for a, Z in V.items()}
q = {a: fit_q(Im)[0] for a, Im in C.items()}
rep = json.load(open(f'results/prof/repro/repro_{sid}.json'))
assert max(abs(q[a] - rep[f'{a}_mine']) for a in ('orig', 'div', 'reg')) < 1e-12
rs = np.random.default_rng([int(sid), 7])
qf = {'reg': [], 'mk': []}
for _ in range(10):
    f2 = halves(cond, rs)
    qf['reg'].append(fit_q(curve(M + cv_ols_remove(R, g, cond, f2)))[0])
    qf['mk'].append(fit_q(curve(mk_correct(Y, cond, g, f2, 'floor5')[0]))[0])
D = dg['D']; km = 0.5 * (dg['k'][0] + dg['k'][1])
out = dict(session=sid, N=int(Y.shape[1]), T=int(len(Y)), q=q, I_end={a: float(Im[-1]) for a, Im in C.items()},
           curves={a: Im.tolist() for a, Im in C.items()}, q_folds=qf,
           k_half_r=float(np.corrcoef(*dg['k'])[0, 1]), k_median=float(np.median(km)), frac_k_neg=float((km < 0).mean()),
           f_D_lt05=float((D < .5).mean()), f_D_lt01=float((D < .1).mean()), f_D_lt0=float((D < 0).mean()),
           n_neu_D_lt05=int((D < .5).any(0).sum()))
json.dump(out, open(f'results/prof/mk/real_{sid}.json', 'w'))
print(sid, {a: round(v * 1e3, 3) for a, v in q.items()}, flush=True)
