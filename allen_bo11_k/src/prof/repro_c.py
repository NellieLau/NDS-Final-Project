"""Reproduce Plan C orig / divide / regress q for one session with K's exact code path and RNG order
(run_factors.py: rng = default_rng(sid); perms (400) drawn first, then fold = halves(cond, rng))."""
import sys, json
import numpy as np
sys.path.insert(0, 'src/exp_factors')
from common import conditions, measure, residuals, halves, cv_ols_remove, gain_estimate, VISUAL, stats, curves

def plan_c_inputs(sid):
    rng = np.random.default_rng(int(sid))
    d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
    X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
    v1 = AREA == 'VISp'
    m = VALID[:, v1].all(1)
    Y = X[np.ix_(m, v1)]
    Y = Y[:, Y.std(0) > 0]
    di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
    N = Y.shape[1]
    perms = np.array([rng.permutation(N) for _ in range(400)])
    fold = halves(cond, rng)
    ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
    kind = 'nonvisual'
    if ref.sum() < 20:
        ref = np.isin(AREA, VISUAL) & ~v1 & VALID[m].all(0); kind = 'outside'
    g = np.clip(gain_estimate(X[np.ix_(m, ref)], cond), 0.1, None)
    return dict(Y=Y, di=di, cond=cond, n_ori=n_ori, n_tf=n_tf, perms=perms, fold=fold, g=g, kind=kind,
                n_ref=int(ref.sum()), X=X, AREA=AREA, VALID=VALID, m=m, d=d)

if __name__ == '__main__':
    sid = sys.argv[1]
    P = plan_c_inputs(sid)
    meas = lambda Z: measure(Z, P['di'], P['cond'], P['n_ori'], P['n_tf'], P['perms'])['q']
    R, M = residuals(P['Y'], P['cond'])
    versions = dict(orig=P['Y'], div=P['Y'] / P['g'][:, None], reg=M + cv_ols_remove(R, P['g'], P['cond'], P['fold']))
    q = {a: meas(Z) for a, Z in versions.items()}
    cur = {a: curves(*stats(Z, P['di'], P['cond'], P['n_ori'], P['n_tf']), P['perms']).tolist() for a, Z in versions.items()}
    k = json.load(open(f'results/exp_factors/fac_{sid}_main.json'))
    ref = dict(orig=k['orig']['q'], div=k['main']['total_gain']['q'], reg=k['gainreg']['total']['q'])
    res = dict(session=sid, N=int(P['Y'].shape[1]), T=int(len(P['Y'])), kN=k['N'], kT=k['trials'],
                          **{f'{a}_mine': q[a] for a in q}, **{f'{a}_K': ref[a] for a in ref},
                          maxabsdiff=max(abs(q[a] - ref[a]) for a in q), ref_kind=P['kind'], n_ref=P['n_ref'])
    json.dump(dict(**res, curves=cur), open(f'results/prof/repro/repro_{sid}.json', 'w'))
    print(json.dumps(res))
