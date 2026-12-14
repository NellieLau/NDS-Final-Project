"""Fair 2x2 on real V1 (method div/sub x cross-fitting 2/10 folds), all cells via subcorr.correct_v2 (eb=False), identical
Plan C inputs (Y, 400 orderings, g_hat, estimator). Partitions: 2-fold = Plan C fold + 4 extra stratified halves; 10-fold =
the seed used before + 4 extra; division and subtraction always share the partition. Controls: g_hat shuffled within condition.
Label audit: (i) g_hat with label-free (global-mean) normalisation vs Plan C's condition-normalised g_hat; (ii) finite-step
cost of label-free decoding for subtraction: a decoder that does not know which of two adjacent stimuli occurred must use the
midpoint coefficient k_i (mu_i(s1)+mu_i(s2))/2 and keeps the residual +-k_i dmu_i/2 * dg; its covariance
var(dg) * mean_pairs (k o dmu/2)(k o dmu/2)' is added to the pooled covariance inside the same Plan C estimator.
Usage: python -I src/prof/fair_real.py <sid>"""
import sys, json
import numpy as np
sys.path.insert(0, 'src/exp_factors'); sys.path.insert(0, 'src/prof')
from common import halves, stats, curves, fit_q
from repro_c import plan_c_inputs
from subcorr import correct_v2, kfolds, fit_k_eb

sid = sys.argv[1]
P = plan_c_inputs(sid)
Y, cond, g, perms = P['Y'], P['cond'], P['g'], P['perms']
n_ori, n_tf = P['n_ori'], P['n_tf']; NC = n_ori * n_tf
st = lambda Z: stats(Z, P['di'], cond, n_ori, n_tf)
rs = np.random.default_rng([int(sid), 31])
TWO = [P['fold']] + [halves(cond, rs) for _ in range(4)]
TEN = [kfolds(cond, 10, np.random.default_rng([int(sid), 21]))] + [kfolds(cond, 10, rs) for _ in range(4)]
CELLS = {'div2': ('div', TWO), 'div10': ('div', TEN), 'sub2': ('sub', TWO), 'sub10': ('sub', TEN)}
out = dict(session=sid, N=int(Y.shape[1]), q={c: [] for c in CELLS}, I_end={c: [] for c in CELLS}, curves={})
Fo, So, nuo, To = st(Y); Io = curves(Fo, So, nuo, To, perms)
out['q_orig'], out['I_end_orig'], out['curves']['orig'] = fit_q(Io)[0], float(Io[-1]), Io.tolist()
for p in range(5):
    for c, (m, folds) in CELLS.items():
        Z = correct_v2(Y, cond, g, folds[p], m, False, NC)
        Fz, Sz, nu, Tz = st(Z); Im = curves(Fz, Sz, nu, Tz, perms)
        out['q'][c].append(fit_q(Im)[0]); out['I_end'][c].append(float(Im[-1]))
        if p == 0:
            out['curves'][c] = Im.tolist()
            if m == 'sub':          # label-free finite-step audit
                k = np.mean([fit_k_eb(Y[folds[0] != j], cond[folds[0] != j], g[folds[0] != j], False)[0]
                             for j in np.unique(folds[0])], 0)
                Mc = np.array([Y[cond == q].mean(0) for q in range(NC)])
                gc = g - np.array([g[cond == q].mean() for q in range(NC)])[cond]
                dm = np.array([Mc[((kk + 1) % n_ori) * n_tf + t] - Mc[kk * n_tf + t] for kk in range(n_ori) for t in range(n_tf)])
                U = k[None] * dm / 2
                E = gc.var() * U.T @ U / len(U)
                Il = curves(Fz, Sz + E, nu, Tz, perms)
                out[f'labelfree_{c}'] = dict(q=fit_q(Il)[0], I_end=float(Il[-1]), I_ratio_end=float(Il[-1] / Im[-1]),
                                             I_ratio_10=float(Il[9] / Im[9]), curve=Il.tolist())
assert abs(out['q']['div2'][0] - json.load(open(f'results/prof/mk/real_{sid}.json'))['q']['mk']) < 1e-12
assert abs(out['q']['sub10'][0] - json.load(open(f'results/prof/mk/sub_real_{sid}.json'))['q']['sub10']) < 1e-12
out['shuf'] = {c: dict(q=[], I_end=[]) for c in CELLS}
for r in range(3):
    perm = np.arange(len(g))
    for q_ in np.unique(cond):
        ix = np.flatnonzero(cond == q_); perm[ix] = rs.permutation(ix)
    for c, (m, folds) in CELLS.items():
        Im = curves(*st(correct_v2(Y, cond, g[perm], folds[0], m, False, NC)), perms)
        out['shuf'][c]['q'].append(fit_q(Im)[0]); out['shuf'][c]['I_end'].append(float(Im[-1]))
# (i) label dependence of the gain estimate itself
ref = (~np.isin(P['AREA'], __import__('common').VISUAL)) & P['VALID'][P['m']].all(0)
if ref.sum() < 20:
    ref = np.isin(P['AREA'], __import__('common').VISUAL) & (P['AREA'] != 'VISp') & P['VALID'][P['m']].all(0)
Xr = P['X'][np.ix_(P['m'], ref)]
g_lf = Xr.sum(1) / Xr.mean(0).sum()
cm = lambda v: v - np.array([v[cond == q].mean() for q in range(NC)])[cond]
out['ghat_audit'] = dict(corr_raw=float(np.corrcoef(g, g_lf)[0, 1]), corr_within=float(np.corrcoef(cm(g), cm(g_lf))[0, 1]),
                         eta2_stim_glf=float(1 - cm(g_lf).var() / g_lf.var()))
json.dump(out, open(f'results/prof/mk/fair_real_{sid}.json', 'w'))
print(sid, {c: round(v[0] * 1e3, 3) for c, v in out['q'].items()}, flush=True)
