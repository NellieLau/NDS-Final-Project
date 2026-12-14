"""Real V1, all methods on identical Plan C inputs (same Y, 400 orderings, fold, g_hat, q fit):
orig / div / reg / mk (neuron-specific division, floor5) / sub (stimulus-dependent subtraction, kind given).
Controls: every method re-run with g_hat shuffled within condition (no real gain link: any change is artifact);
10 extra folds for sub; signal preservation |f'_method - f'_orig| / |f'_orig|; median per-neuron variance ratio.
Usage: python -I src/prof/sub_real.py <sid> [kind=mult]"""
import sys, json
import numpy as np
sys.path.insert(0, 'src/exp_factors'); sys.path.insert(0, 'src/prof')
from common import residuals, halves, cv_ols_remove, stats, curves, fit_q
from repro_c import plan_c_inputs
from mkcorr import mk_correct
from subcorr import sub_correct, correct_v2, kfolds

sid = sys.argv[1]; KIND = sys.argv[2] if len(sys.argv) > 2 else 'mult'
P = plan_c_inputs(sid)
Y, cond, g, fold, perms = P['Y'], P['cond'], P['g'], P['fold'], P['perms']
NC = P['n_ori'] * P['n_tf']
R, M = residuals(Y, cond)
st = lambda Z: stats(Z, P['di'], cond, P['n_ori'], P['n_tf'])


F10 = kfolds(cond, 10, np.random.default_rng([int(sid), 21]))      # same 10-fold seed as the simulation


def methods(gg, f=fold, f10=F10):
    return dict(div=Y / gg[:, None], reg=M + cv_ols_remove(R, gg, cond, f), mk=mk_correct(Y, cond, gg, f, 'floor5')[0],
                sub2=sub_correct(Y, cond, gg, f, KIND, NC), sub10eb=correct_v2(Y, cond, gg, f10, 'sub', True, NC),
                sub10=correct_v2(Y, cond, gg, f10, 'sub', False, NC), div10eb=correct_v2(Y, cond, gg, f10, 'div', True, NC))


F0, S0 = st(Y)[:2]
out = dict(session=sid, N=int(Y.shape[1]), kind=KIND, q={}, I_end={}, curves={}, signal_err={}, var_ratio={})
for nm, Z in dict(orig=Y, **methods(g)).items():
    Fz, S, nu, Tz = st(Z); Im = curves(Fz, S, nu, Tz, perms)
    out['q'][nm] = fit_q(Im)[0]; out['I_end'][nm] = float(Im[-1]); out['curves'][nm] = Im.tolist()
    out['signal_err'][nm] = float(np.linalg.norm(Fz - F0) / np.linalg.norm(F0))
    out['var_ratio'][nm] = float(np.median(np.diag(S) / np.diag(S0)))
rep = json.load(open(f'results/prof/repro/repro_{sid}.json'))
assert max(abs(out['q'][a] - rep[f'{a}_mine']) for a in ('orig', 'div', 'reg')) < 1e-12
assert abs(out['q']['mk'] - json.load(open(f'results/prof/mk/real_{sid}.json'))['q']['mk']) < 1e-12
rs = np.random.default_rng([int(sid), 13])
out['shuf'] = {}
for r in range(3):
    perm = np.arange(len(g))
    for c in np.unique(cond):
        ix = np.flatnonzero(cond == c); perm[ix] = rs.permutation(ix)
    for nm, Z in methods(g[perm]).items():
        Im = curves(*st(Z), perms)
        d = out['shuf'].setdefault(nm, dict(q=[], I_end=[], I10=[]))
        d['q'].append(fit_q(Im)[0]); d['I_end'].append(float(Im[-1])); d['I10'].append(float(Im[9]))
out['q_folds_sub10eb'] = [fit_q(curves(*st(correct_v2(Y, cond, g, kfolds(cond, 10, rs), 'sub', True, NC)), perms))[0] for _ in range(10)]
json.dump(out, open(f'results/prof/mk/sub_real_{sid}.json', 'w'))
print(sid, {a: round(v * 1e3, 3) for a, v in out['q'].items()}, flush=True)
