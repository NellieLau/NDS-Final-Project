"""Null control for the signal-axis fan (SQ1): the same fan / fan_share as fan.py on the raw V1 responses, but with
g_hat permuted within each stimulus condition (keeps the distribution of g_hat and every condition mean, breaks its
trial-by-trial link to V1). If the 14% fan share were a by-product of the estimator, it would survive the shuffle.
Usage: python -I src/mech/fan_null.py <sid> out.json [n_shuffles=20]
Axes, fold, dg centring and the fan definition are identical to fan.py (axes_stats copied verbatim)."""
import os, sys, json, numpy as np
sys.path.insert(0, 'src/exp_factors')
sys.path.insert(0, 'src/prof' if os.path.isdir('src/prof') else '/scratch/qt2113/nellie_repo/allen_bo11_k/src/prof')
from common import conditions, halves, gain_estimate, VISUAL
from subcorr import center_within

sid, out = sys.argv[1], sys.argv[2]
NS = int(sys.argv[3]) if len(sys.argv) > 3 else 20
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


def centred(g):
    dg = np.zeros(T)
    for h in (0, 1):
        te = np.flatnonzero(fold == h)
        dg[te] = center_within(g, cond, te)
    return dg


def axes_stats(Z, dg):
    num_f = den_f = h2g = ssig = 0.0
    for h in (0, 1):
        tr, te = fold != h, fold == h
        for k in range(n_ori):
            k2 = (k + 1) % n_ori
            for t in range(n_tf):
                cA, cB = k * n_tf + t, k2 * n_tf + t
                iA, iB = tr & (cond == cA), tr & (cond == cB)
                if iA.sum() < 2 or iB.sum() < 2:
                    continue
                muA, muB = Z[iA].mean(0), Z[iB].mean(0)
                mm, D = (muA + muB) / 2, muB - muA
                mh = mm / np.linalg.norm(mm)
                Dp = D - (D @ mh) * mh
                half = np.linalg.norm(Dp) / 2
                sh = Dp / np.linalg.norm(Dp)
                for c, side in ((cA, -1), (cB, 1)):
                    j = te & (cond == c)
                    x = Z[j] - mm
                    num_f += side * ((x @ sh) @ dg[j]); den_f += half * (dg[j] @ dg[j])
                    h2g += half ** 2 * (dg[j] @ dg[j]); ssig += ((x @ sh - side * half) ** 2).sum()
    fan = num_f / den_f
    return float(fan), float(fan ** 2 * h2g / ssig)


real = axes_stats(Y, centred(g0))
rs = np.random.default_rng([int(sid), 99])
null = []
for _ in range(NS):
    g = g0.copy()
    for c in np.unique(cond):
        ix = np.flatnonzero(cond == c); g[ix] = g0[rs.permutation(ix)]
    null.append(axes_stats(Y, centred(g)))
res = dict(session=sid, fan=real[0], fan_share=real[1], null_fan=[a for a, _ in null], null_share=[b for _, b in null])
json.dump(res, open(out, 'w'))
print(sid, 'fan %.2f share %.3f | null fan %.2f share %.3f' % (real[0], real[1], np.median(res['null_fan']), np.median(res['null_share'])), flush=True)
