"""Supplementary/comparative: the ceiling-vs-tax test on Rumyantsev et al. 2020's own data (Zenodo 12522419).

5 mice, +-30 deg drifting gratings, stationary trials only, deconvolved calcium activity.
Activity summed over bins with t <= 1.11 s (their cumulative-decoder interval).
Gain reference = the mouse's own neurons not in the decoded subset ("complement", the only option in single-area data;
matches --ref complement for the Allen data).  Same estimators as the Allen pipeline:
  unbiased d'^2, split-half sigma_g^2 and Var(delta), ceiling prediction eps0* = (sigma_g^2 - Var(delta))/4,
  Delta_g(n) = eps0 + c/n fit, bootstrap CIs over subsets, phi = eps0/eps0*,
  coupling heterogeneity CV_true(beta) from split-trial covariance.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import coupling_cv_split, dprime2, fit_scaling, gain_estimate, gain_variance_split, shuffle_within

ROOT = Path(__file__).resolve().parents[1]
B = 300
m = sio.loadmat(ROOT / "data/raw/rumyantsev2020/AllOlegData_30Deg.mat", squeeze_me=True, struct_as_record=False)
D = m["AllData_30Deg"]
rng = np.random.default_rng(0)
rows, summ = [], []
for mouse in D._fieldnames:
    s = getattr(D, mouse)
    t = np.atleast_1d(s.time)
    X = s.data[:, t <= 1.11, :].sum(1).T
    lab = np.atleast_1d(s.stimulus)
    X = X[:, X.std(0) > 0]
    iA, iB = lab == lab.min(), lab == lab.max()
    N = X.shape[1]
    nu = iA.sum() + iB.sum() - 2
    ns = [n for n in [25, 50, 100, 200, 300, 400, 500] if n < 0.85 * nu and n < N / 2]
    s2s, vds = [], []
    for n in ns:
        for r in range(20):
            perm = rng.permutation(N)
            sub, ref = perm[:n], perm[n:]
            g = gain_estimate(X[:, ref], lab)
            if r < 4:
                a_, b_ = gain_variance_split(X[:, ref], lab, rng, nsplit=4)
                s2s.append(a_); vds.append(b_)
            A, B_ = X[iA][:, sub], X[iB][:, sub]
            rows.append(dict(mouse=mouse, n=n, rep=r, real=dprime2(A, B_),
                             shuf=dprime2(shuffle_within(A, rng), shuffle_within(B_, rng)),
                             gnorm=dprime2(A / g[iA, None], B_ / g[iB, None])))
    # coupling heterogeneity: half the neurons decoded-side, gain from the other half
    perm = rng.permutation(N)
    g_half = gain_estimate(X[:, perm[N // 2:]], lab)
    mb, cvb, rb = coupling_cv_split(X[:, perm[: N // 2]], g_half, lab)
    s2, vd = float(np.mean(s2s)), float(np.mean(vds))
    q = pd.DataFrame([r for r in rows if r["mouse"] == mouse])
    nsa = np.array(ns, float)
    arrs = {n: q[q.n == n][["real", "gnorm", "shuf"]].to_numpy() for n in ns}

    def stat(M):
        dg = 1 / M[:, 0] - 1 / M[:, 1]
        e0, c = np.linalg.lstsq(np.c_[np.ones_like(nsa), 1 / nsa], dg, rcond=None)[0]
        return np.array([e0, 1 - M[-1, 0] / M[-1, 1], fit_scaling(nsa, M[:, 0])[1], fit_scaling(nsa, M[:, 1])[1]])

    pt = stat(np.array([arrs[n].mean(0) for n in ns]))
    bt = np.array([stat(np.array([arrs[n][rng.integers(0, len(arrs[n]), len(arrs[n]))].mean(0) for n in ns]))
                   for _ in range(B)])
    lo, hi = np.percentile(bt, [2.5, 97.5], axis=0)
    pred = (s2 - vd) / 4
    summ.append(dict(mouse=mouse, neurons=N, trials=int(iA.sum() + iB.sum()), n_max=ns[-1],
                     sigma_g2=s2, var_delta=vd, pred=pred, eps0=pt[0], eps0_lo=lo[0], eps0_hi=hi[0],
                     phi=pt[0] / pred, phi_lo=lo[0] / pred, phi_hi=hi[0] / pred,
                     tax=pt[1], tax_lo=lo[1], tax_hi=hi[1],
                     eps_real=pt[2], eps_real_lo=lo[2], eps_real_hi=hi[2], eps_norm=pt[3],
                     gain_share_of_eps=pt[0] / pt[2] if pt[2] > 0 else np.nan,
                     d2_real=arrs[ns[-1]][:, 0].mean(), d2_shuf=arrs[ns[-1]][:, 2].mean(),
                     d2_norm=arrs[ns[-1]][:, 1].mean(), beta_mean=mb, beta_cv_true=cvb, beta_split_r=rb))
    print(f"{mouse}: N={N}, n<={ns[-1]}, sigma_g2={s2:.4f}, var_delta={vd:.4f}, beta CV_true={cvb:.2f}", flush=True)

pd.DataFrame(rows).to_csv(ROOT / "results/rumyantsev_reanalysis.csv", index=False)
T = pd.DataFrame(summ)
T.to_csv(ROOT / "results/rumyantsev_reanalysis_summary.csv", index=False)
pd.set_option("display.width", 250)
print(T.round(4).to_string(index=False))
