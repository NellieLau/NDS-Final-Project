"""Geometry of V1 noise in the plane spanned by the mean-response axis m_hat and the signal axis s_hat (SQ1 d).
For every adjacent direction pair x TF x trial half (same axes, fold and dg as fan.py): test trials are projected on
m_hat and s_hat and divided by |m| (so 1 = the size of the mean response). Per mouse and stimulus side (A = -1, B = +1):
  cov     2x2 covariance of the trial deviations from the stimulus mean (trial-to-trial noise in this plane)
  push    regression slope of the 2-D deviation on dg (how the gain moves the trial), and the gain-explained cov
  h, a    half signal separation along s_hat and along m_hat (stimulus means at (1 -/+ a, -/+ h))
Null: the same with g_hat permuted within condition (20 shuffles). Output: results/mech/plane/plane_<sid>.json
Usage: python -I src/mech/plane.py <sid> out.json [version=raw|sub]  (sub = stimulus-dependent subtraction, sub10eb as in Nellie's sub_real.py)"""
import os, sys, json, numpy as np
sys.path.insert(0, 'src/exp_factors')
sys.path.insert(0, 'src/prof' if os.path.isdir('src/prof') else '/scratch/qt2113/nellie_repo/allen_bo11_k/src/prof')
from common import conditions, halves, gain_estimate, VISUAL
from subcorr import center_within, correct_v2, kfolds

sid, out = sys.argv[1], sys.argv[2]
VER = sys.argv[3] if len(sys.argv) > 3 else 'raw'
rng = np.random.default_rng(int(sid) + 7)                     # same stream as fan.py -> same fold
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
m = VALID[:, AREA == 'VISp'].all(1)
Y = X[np.ix_(m, AREA == 'VISp')]
Y = Y[:, Y.std(0) > 0]
di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
T = len(Y)
ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
if ref.sum() < 20:
    ref = np.isin(AREA, VISUAL) & (AREA != 'VISp') & VALID[m].all(0)
g0 = np.clip(gain_estimate(X[np.ix_(m, ref)], cond), 0.1, None)
fold = halves(cond, rng)
if VER == 'sub':                                               # same 10-fold partition and estimator as sub_real.py
    Y = correct_v2(Y, cond, g0, kfolds(cond, 10, np.random.default_rng([int(sid), 21])), 'sub', True, n_ori * n_tf)


def centred(g):
    dg = np.zeros(T)
    for h in (0, 1):
        te = np.flatnonzero(fold == h)
        dg[te] = center_within(g, cond, te)
    return dg


def collect(dg):
    """per side: list of (p, s) deviations from the own-stimulus training mean, their dg; pair geometry h, a"""
    P = {-1: [], 1: []}; G = {-1: [], 1: []}; H, A = [], []
    for h in (0, 1):
        tr, te = fold != h, fold == h
        for k in range(n_ori):
            k2 = (k + 1) % n_ori
            for t in range(n_tf):
                cA, cB = k * n_tf + t, k2 * n_tf + t
                iA, iB = tr & (cond == cA), tr & (cond == cB)
                if iA.sum() < 2 or iB.sum() < 2:
                    continue
                muA, muB = Y[iA].mean(0), Y[iB].mean(0)
                mm, D = (muA + muB) / 2, muB - muA
                nm = np.linalg.norm(mm); mh = mm / nm
                Dp = D - (D @ mh) * mh; sh = Dp / np.linalg.norm(Dp)
                H.append(np.linalg.norm(Dp) / 2 / nm); A.append((D @ mh) / 2 / nm)
                for c, side, mu in ((cA, -1, muA), (cB, 1, muB)):
                    j = te & (cond == c)
                    x = Y[j] - mu
                    P[side].append(np.c_[x @ mh, x @ sh] / nm); G[side].append(dg[j])
    return {s: (np.vstack(P[s]), np.concatenate(G[s])) for s in (-1, 1)}, float(np.median(H)), float(np.median(A))


def summarise(dg):
    D_, h, a = collect(dg)
    o = dict(h=h, a=a)
    for s, (Pm, gg) in D_.items():
        Pc = Pm - Pm.mean(0); gc = gg - gg.mean()
        b = Pc.T @ gc / (gc @ gc)                              # push per unit dg (2-vector)
        o[str(s)] = dict(cov=np.cov(Pc.T).tolist(), push=b.tolist(), gain_cov=(np.outer(b, b) * gc.var()).tolist(), sd_dg=float(gc.std()))
    return o


res = dict(session=sid, version=VER, real=summarise(centred(g0)))
rs = np.random.default_rng([int(sid), 99])
nulls = []
for _ in range(20):
    g = g0.copy()
    for c in np.unique(cond):
        ix = np.flatnonzero(cond == c); g[ix] = g0[rs.permutation(ix)]
    s_ = summarise(centred(g)); nulls.append({k: s_[k]['push'] for k in ('-1', '1')})
res['null_push'] = nulls
json.dump(res, open(out, 'w'))
r = res['real']
print(sid, 'h %.3f a %.3f | push A %s B %s' % (r['h'], r['a'], np.round(r['-1']['push'], 3), np.round(r['1']['push'], 3)), flush=True)
