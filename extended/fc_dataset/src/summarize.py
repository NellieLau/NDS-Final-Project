"""Formula-level summary across mice (the ceiling-vs-tax test, T5).

Per mouse / state / contrast / reference / group / separation:
   Delta_g(n) = 1/d'^2_real(n) - 1/d'^2_gain-norm(n) = eps0 + c/n        (weighted LS over n >= 20)
   ceiling prediction (uniform coupling b of the decoded group to the reference gain):
        eps0* = ((2b - 1) sigma_g^2 - Var(delta)) / 4
        (real data carry b^2 sigma_g^2; dividing by the noisy g_hat leaves (b-1)^2 sigma_g^2 + Var(delta).
         b = attenuation-corrected mean coupling; b = 1 by construction for the complement reference.
         phi is reported only where b >= 0.75, otherwise eps0* is too small for a stable ratio.)
   direct ceiling test (T3, no extrapolation, no normalization):  R = d'^2_real(n_max) * b^2 sigma_g^2 / 4
        uniform coupling implies R <= 1 at every n
   realized fraction of the ceiling:  phi = eps0 / eps0*     (phi ~ 1 ceiling, phi ~ 0 tax)
   tax = 1 - d'^2_real / d'^2_norm at the largest n
   Delta_s(n_max) = 1/d'^2_real - 1/d'^2_shuffled  (> 0: correlations hurt)
95% CIs: bootstrap over random neuron subsets (within mouse).  Group level: per-mouse values, Wilcoxon signed-rank
(eps0* - eps0 > 0), count of mice whose upper CI < eps0*, and median phi with a bootstrap-over-mice CI.
"""
import glob
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
warnings.filterwarnings("ignore", message="All-NaN slice encountered")
rng = np.random.default_rng(0)
B = 300
NMIN = 20


def fit(ns, y):
    A = np.c_[np.ones_like(ns, dtype=float), 1 / ns]
    return np.linalg.lstsq(A, y, rcond=None)[0]


def per_mouse(d, gain):
    out = []
    keys = ["session", "state", "contrast", "ref", "group", "sep"]
    has_shuf = "shuf" in d.columns
    for k, q in d[d.n >= NMIN].groupby(keys):
        # average over pairs of the same separation within each (n, rep)
        cols = ["real", "gnorm"] + (["shuf"] if has_shuf and q.shuf.notna().all() else [])
        r = q.groupby(["n", "rep"])[cols].mean()
        ns = np.sort(r.index.get_level_values(0).unique()).astype(float)
        if len(ns) < 3:
            continue
        arrs = {n: r.loc[int(n)].to_numpy() for n in ns}            # reps x cols

        def stat(means):                                            # means: len(ns) x cols
            dg = 1 / means[:, 0] - 1 / means[:, 1]
            e0, c = fit(ns, dg)
            tax = 1 - means[-1, 0] / means[-1, 1]
            ds = 1 / means[-1, 0] - 1 / means[-1, 2] if means.shape[1] > 2 else np.nan
            return np.array([e0, c, tax, ds, means[-1, 0], means[-1, 1]])

        point = stat(np.array([arrs[n].mean(0) for n in ns]))
        boots = np.empty((B, 6))
        for b in range(B):
            boots[b] = stat(np.array([arrs[n][rng.integers(0, len(arrs[n]), len(arrs[n]))].mean(0) for n in ns]))
        lo, hi = np.nanpercentile(boots, [2.5, 97.5], axis=0)
        gk = gain[(gain.session == k[0]) & (gain.state == k[1]) & (gain.contrast == k[2]) & (gain.ref == k[3])
                  & (gain.group == k[4])]
        if gk.empty:
            continue
        s2, vd = float(gk.sigma_g2.iloc[0]), float(gk.var_delta.iloc[0])
        if str(k[3]).startswith("complement"):
            b = 1.0
        else:
            b = float(gk.beta_mean.iloc[0]) * (s2 + vd) / s2 if s2 > 0 else np.nan   # undo attenuation by Var(delta)
        pred = ((2 * b - 1) * s2 - vd) / 4
        ok = pred > 0 and b >= 0.75
        ceil = 4 / (b ** 2 * s2) if s2 > 0 else np.nan
        out.append(dict(zip(keys, k), n_max=int(ns[-1]), sigma_g2=s2, var_delta=vd, b=b, pred=pred,
                        pred_b1=(s2 - vd) / 4,
                        eps0=point[0], eps0_lo=lo[0], eps0_hi=hi[0], c=point[1],
                        phi=point[0] / pred if ok else np.nan,
                        phi_lo=lo[0] / pred if ok else np.nan, phi_hi=hi[0] / pred if ok else np.nan,
                        R=point[4] / ceil, R_lo=lo[4] / ceil, R_hi=hi[4] / ceil,
                        tax=point[2], tax_lo=lo[2], tax_hi=hi[2], Ds=point[3], Ds_lo=lo[3], Ds_hi=hi[3],
                        d2_real=point[4], d2_norm=point[5],
                        beta_cv_true=float(gk.beta_cv_true.iloc[0]), r_gain_speed=float(gk.r_gain_logspeed.iloc[0])))
    return pd.DataFrame(out)


def group_level(T):
    rows = []
    for k, q in T.groupby(["state", "contrast", "ref", "group", "sep"]):
        q = q.dropna(subset=["eps0", "pred"])
        if len(q) < 3:
            continue
        diff = q.pred - q.eps0
        p = wilcoxon(diff, alternative="greater").pvalue if len(q) >= 5 else np.nan
        pR = wilcoxon(np.log(q.R.clip(lower=1e-6)), alternative="greater").pvalue if len(q) >= 5 else np.nan
        phis = q.phi.dropna().to_numpy()
        bm = [np.median(rng.choice(phis, len(phis))) for _ in range(2000)] if len(phis) else [np.nan]
        rows.append(dict(zip(["state", "contrast", "ref", "group", "sep"], k), mice=len(q),
                         eps0_med=q.eps0.median(), pred_med=q.pred.median(), mice_phi=len(phis),
                         phi_med=np.median(phis) if len(phis) else np.nan,
                         phi_lo=np.percentile(bm, 2.5), phi_hi=np.percentile(bm, 97.5),
                         R_med=q.R.median(), mice_R_above_1=int((q.R > 1).sum()), wilcoxon_p_R=pR,
                         mice_CI_below_ceiling=int((q.eps0_hi < q.pred).sum()), wilcoxon_p=p,
                         tax_med=q.tax.median(), tax_min=q.tax.min(), tax_max=q.tax.max(),
                         mice_Ds_pos=int((q.Ds_lo > 0).sum()) if q.Ds.notna().any() else np.nan,
                         beta_cv_med=q.beta_cv_true.median(), r_speed_med=q.r_gain_speed.median()))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_scaling.csv")))])
    gain = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_gain.csv")))])
    d["session"] = d.session.astype(str); gain["session"] = gain.session.astype(str)
    T = per_mouse(d, gain)
    T.to_csv(ROOT / "results/summary_per_mouse.csv", index=False)
    G = group_level(T)
    G.to_csv(ROOT / "results/summary_group.csv", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_rows", 400)
    show = G[G.group.isin(["CTX", "VISp", "LP", "LGd"]) & (G.sep == 45)]
    print(show.round(4).to_string(index=False))
