"""Professor's question to Nellie: does greater squared alignment of the dominant noise mode with the signal predict a
bigger change in saturation after gain correction? X and Y are estimated on independent trial partitions.

Definitions (fixed before looking at any association):
  data      Plan C V1 matrix (K: VALID V1 trials, units with sd > 0), 40 direction x TF conditions, Hz
  partition stimulus-stratified halves P1 / P2 (K's halves(): half of every condition's trials), R_PART repetitions
  X_P       squared alignment cos^2(e1, f'_p) of the uncorrected noise mode with the signal, from partition P only:
            inside P, stratified sub-halves a/b (NSUB splits, both directions): e1 = top eigenvector of the pooled
            within-condition covariance of a; f'_p (8 adjacent-direction pairs, TF-averaged, as Plan C stats()) from b;
            unbiased: num = (e1.f)^2 - Var(e1.f), den = |f|^2 - sum_i Var(f_i) (Var from b's pooled covariance and
            b's per-condition trial counts); X_P = sum(num) / sum(den) over pairs, sub-splits, directions
  Y_P       Plan C on partition P only (same 400 orderings for orig / div / reg; g_hat recomputed from P's non-visual
            units with LOO means inside P, clip 0.1; regression = cv_ols_remove with a stratified fold inside P):
            Y_div = q_div - q_orig,  Y_reg = q_reg - q_orig
  pairing   only cross-partition pairs (X_P1, Y_P2) and (X_P2, Y_P1) are ever correlated
Extra per partition: N-matched X at N0 = 35 neurons (20 random subsets, same sub-split scheme), q_orig, q_div, q_reg.
Usage: python -I src/prof/align_sat.py <session_id> [R_PART=10] [NSUB=5]
"""
import sys, json, time
import numpy as np
sys.path.insert(0, 'src/exp_factors')
from common import (conditions, measure, residuals, halves, cv_ols_remove, gain_estimate, VISUAL, DTH)

sid = sys.argv[1]
R_PART = int(sys.argv[2]) if len(sys.argv) > 2 else 10
NSUB = int(sys.argv[3]) if len(sys.argv) > 3 else 5
N0, NSET = 35, 20
rng = np.random.default_rng([2026, int(sid)])
t_start = time.time()

d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
v1 = AREA == 'VISp'
m = VALID[:, v1].all(1)
Y = X[np.ix_(m, v1)]
Y = Y[:, Y.std(0) > 0]
di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
ref_kind = 'nonvisual'
if ref.sum() < 20:
    ref = np.isin(AREA, VISUAL) & ~v1 & VALID[m].all(0); ref_kind = 'outside'
Xref = X[np.ix_(m, ref)]
N, T = Y.shape[1], len(Y)
perms = np.array([rng.permutation(N) for _ in range(400)])
subsets = [rng.choice(N, N0, replace=False) for _ in range(NSET)] if N >= N0 else []


def sig_stats(Z, idx):
    """Plan C signal (8 adjacent pairs, TF-averaged f') and its per-unit sampling variance, from trials idx."""
    c, dd = cond[idx], di[idx]
    nc = n_ori * n_tf
    M = np.zeros((nc, Z.shape[1])); cnt = np.zeros(nc)
    for q in range(nc):
        ix = c == q
        if ix.any():
            M[q] = Z[idx][ix].mean(0); cnt[q] = ix.sum()
    R = Z[idx] - M[c]
    S = R.T @ R / (len(idx) - (cnt > 0).sum())
    Fs, W = [], []                                     # f'_p and w_p = sum over used conditions of 1/n (scaled)
    for kk in range(n_ori):
        k2 = (kk + 1) % n_ori
        ts = [t for t in range(n_tf) if cnt[kk * n_tf + t] > 1 and cnt[k2 * n_tf + t] > 1]
        if not ts:
            continue
        f = np.mean([M[k2 * n_tf + t] - M[kk * n_tf + t] for t in ts], 0) / DTH
        w = sum(1 / cnt[k2 * n_tf + t] + 1 / cnt[kk * n_tf + t] for t in ts) / (len(ts) ** 2 * DTH ** 2)
        Fs.append(f); W.append(w)
    return np.array(Fs), np.array(W), S


def pooled_cov(Z, idx):
    c = cond[idx]
    R = Z[idx].copy()
    for q in np.unique(c):
        ix = c == q
        R[ix] -= R[ix].mean(0)
    return R.T @ R / (len(idx) - len(np.unique(c)))


def x_alignment(P, cols=None):
    """unbiased ratio-of-means cos^2(e1, f') inside partition P (sub-halves a -> e1, b -> f'), both directions."""
    Z = Y if cols is None else Y[:, cols]
    num = den = 0.0
    for _ in range(NSUB):
        sub = halves(cond[P], rng)
        A, B = P[sub == 0], P[sub == 1]
        for a, b in ((A, B), (B, A)):
            lam, E = np.linalg.eigh(pooled_cov(Z, a))
            e1 = E[:, -1]
            Fb, Wb, Sb = sig_stats(Z, b)
            pr = Fb @ e1
            num += float((pr ** 2 - Wb * (e1 @ Sb @ e1)).sum())
            den += float(((Fb ** 2).sum(1) - Wb * np.trace(Sb)).sum())
    return num / den


def y_change(P):
    """Plan C q for orig / divide / regress on partition P alone."""
    YP, cP, dP = Y[P], cond[P], di[P]
    g = np.clip(gain_estimate(Xref[P], cP), 0.1, None)
    fold = halves(cP, rng)
    meas = lambda Z: measure(Z, dP, cP, n_ori, n_tf, perms)['q']
    R, M = residuals(YP, cP)
    q0, qd, qr = meas(YP), meas(YP / g[:, None]), meas(M + cv_ols_remove(R, g, cP, fold))
    return dict(q_orig=q0, q_div=qd, q_reg=qr, Y_div=qd - q0, Y_reg=qr - q0)


rows = []
for r in range(R_PART):
    part = halves(cond, rng)
    for name, P in (('P1', np.flatnonzero(part == 0)), ('P2', np.flatnonzero(part == 1))):
        row = dict(part=r, half=name, X=x_alignment(P), **y_change(P))
        row['X_N0'] = float(np.mean([x_alignment(P, s) for s in subsets])) if subsets else np.nan
        rows.append(row)
    print(sid, 'partition', r, {k: round(v, 5) if isinstance(v, float) else v for k, v in rows[-1].items()},
          '%.0fs' % (time.time() - t_start), flush=True)

# full-data reference values (not used for any association test)
R0, M0 = residuals(Y, cond)
lam, E = np.linalg.eigh(R0.T @ R0 / (T - len(np.unique(cond))))
json.dump(dict(session=sid, N=int(N), trials=int(T), ref_kind=ref_kind, n_ref=int(ref.sum()), R_PART=R_PART,
               NSUB=NSUB, N0=N0, ev1_share=float(lam[-1] / lam.sum()), rows=rows,
               seconds=time.time() - t_start), open(f'results/prof/align/align_{sid}.json', 'w'))
print('saved', sid, '%.0fs' % (time.time() - t_start))
