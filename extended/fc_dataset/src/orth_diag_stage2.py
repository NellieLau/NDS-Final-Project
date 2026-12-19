"""[DIAG] Pre-declared diagnostics for the Stage-2 outcome (CTX). Interpretation rules fixed here before running.

D1  Stage 2 repeated with the gain read out from the CORTICAL COMPLEMENT (cortical units not in the decoded subset)
    instead of non-visual units: is the shortfall of the multiplicative model (V_norm < 0.90, F ~ 0.27) caused by a
    noisy coupling estimate from the weak non-visual gain?  Rule: if V_norm >= 0.90 and F >= 0.5 with the complement
    reference, the Stage-2 shortfall is attributed to measurement; otherwise not.
D3  Single-unit affine test across the 4 directions (all CTX units, 10 stratified half-splits, both directions):
      gain loading  c_is = Cov(x_i, g | s) / Var(g | s)     from half 1   (g from the reference, within half 1)
      mean rate     mu_is                                   from half 2   (independent noise)
      pooled within-unit slope  k_w = sum (c_is - c_i.)(mu_is - mu_i.) / [sum (mu_is - mu_i.)^2 - noise]
      across-unit slope         k_b = sum c_i. mu_i. / sum mu_i.^2          (through the origin)
      multiplicative share      S_mult = k_w / k_b      (pure multiplicative c = beta*mu: ~1; pure additive: 0)
    The denominator of k_w is corrected for the sampling noise of mu (sum_s (1 - 1/S) var_is / T_is).
    Rule (8 mice, bootstrap CI of the median): CI excludes 0 and includes 1 -> multiplicative at the unit level;
    includes 0 and excludes 1 -> additive; excludes both -> affine (mixed); includes both -> underpowered.
    References: non-visual (as Stage 2) and leave-one-unit-out cortical (all other CTX units).
Usage: python src/orth_diag_stage2.py            (D1 needs `python src/orthogonality.py diag_complement <sid>` first)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import loo_means
from orthogonality import OUT, load
from orthogonality_stats import COHORTS, LABEL, PILOT, VALID, boot_ci, wil

lines = []


def say(s=""):
    lines.append(str(s))
    print(s)


# ----------------------------------------------------------------------------- D1
fs = sorted(OUT.glob("*_stage2_diagcomp.csv"))
if fs:
    d = pd.concat([pd.read_csv(f, dtype={"session": str}) for f in fs])
    pm = d.groupby("session")[["V_M1", "V_M2", "V_M3", "V_M4", "V_ceil", "dV_spec", "rho_rot"]].mean()
    pm["V_norm"], pm["F"] = pm.V_M4 / pm.V_ceil, pm.dV_spec / pm.rho_rot
    pm.index = pm.index.map(LABEL)
    say("D1 - Stage 2 with the cortical-complement gain reference (CTX, all 6 pairs)")
    say(pm.round(3).to_string())
    for coh, ss in COHORTS.items():
        x = pm.loc[[LABEL[s] for s in ss]]
        ci = boot_ci(x.F)
        say(f"  {coh}: V_norm median {x.V_norm.median():.3f}; dV_spec > 0 in {(x.dV_spec > 0).sum()}/{len(x)}, "
            f"p = {wil(x.dV_spec, 'greater'):.4f}; F median {x.F.median():.3f} [{ci[0]:.3f}, {ci[1]:.3f}]; "
            f"V M4 {x.V_M4.median():.3f} vs M1 {x.V_M1.median():.3f} (p = {wil(x.V_M4 - x.V_M1, 'greater'):.4f}) "
            f"vs M2 {x.V_M2.median():.3f} (p = {wil(x.V_M4 - x.V_M2, 'greater'):.4f}) vs M3 {x.V_M3.median():.3f}")
    pm.to_csv(OUT / "diag_D1_complement_per_mouse.csv")


# ----------------------------------------------------------------------------- D3
def loadings(X, g, lab):
    """Per unit and direction: Cov(x, g | s) / Var(g | s)."""
    out = []
    for s in np.unique(lab):
        i = lab == s
        gc = g[i] - g[i].mean()
        out.append((X[i] - X[i].mean(0)).T @ gc / (gc @ gc))
    return np.array(out).T                                               # units x directions


def gain_nonvisual(Xref, lab):
    M = loo_means(Xref, lab)
    return Xref.sum(1) / np.maximum(M.sum(1), 1e-9)


def gain_loo_unit(Xc, lab):
    """Leave-one-unit-out cortical gain for every unit: units x trials."""
    M = loo_means(Xc, lab)
    S, MS = Xc.sum(1), M.sum(1)
    return ((S[:, None] - Xc) / np.maximum(MS[:, None] - M, 1e-9)).T


rows = []
for sid in PILOT + VALID:
    X, lab, pops, ref = load(sid, "w0_2")
    Xc, Xr = X[:, pops["CTX"]], X[:, ref]
    rng = np.random.default_rng([31, int(sid)])
    dirs = np.unique(lab)
    for sp in range(10):
        half = np.empty(len(lab), int)
        for s in dirs:
            i = np.flatnonzero(lab == s)
            half[i] = rng.permutation(len(i)) % 2
        for k in (0, 1):
            h, o = half == k, half != k
            mu = np.array([Xc[o & (lab == s)].mean(0) for s in dirs]).T
            var = np.array([Xc[o & (lab == s)].var(0, ddof=1) / (o & (lab == s)).sum() for s in dirs]).T
            for refname in ["non-visual", "cortical LOO"]:
                if refname == "non-visual":
                    c = loadings(Xc[h], gain_nonvisual(Xr[h], lab[h]), lab[h])
                else:
                    G, Xh, lh = gain_loo_unit(Xc[h], lab[h]), Xc[h], lab[h]
                    cols = []
                    for s in dirs:
                        xs = Xh[lh == s].T - Xh[lh == s].T.mean(1, keepdims=True)
                        gs = G[:, lh == s] - G[:, lh == s].mean(1, keepdims=True)
                        cols.append((xs * gs).sum(1) / (gs * gs).sum(1))
                    c = np.array(cols).T
                cw, mw = c - c.mean(1, keepdims=True), mu - mu.mean(1, keepdims=True)
                noise = ((1 - 1 / len(dirs)) * var).sum()
                k_w = (cw * mw).sum() / ((mw ** 2).sum() - noise)
                k_b = (c.mean(1) * mu.mean(1)).sum() / (mu.mean(1) ** 2).sum()
                rows.append(dict(session=sid, mouse=LABEL[sid], ref=refname, split=sp, dir=k, k_w=k_w, k_b=k_b,
                                 mu_within_var_frac=1 - noise / (mw ** 2).sum(), cw_raw=cw.ravel().copy()))
D = pd.DataFrame(rows)
# split-half reliability of the within-unit loading pattern (dir 0 vs dir 1 of the same split)
rel = []
for (sid, ref_, sp), q in D.groupby(["session", "ref", "split"]):
    a, b = q.cw_raw.iloc[0], q.cw_raw.iloc[1]
    rel.append(dict(session=sid, ref=ref_, rel_cw=np.corrcoef(a, b)[0, 1]))
R = pd.DataFrame(rel).groupby(["session", "ref"]).rel_cw.mean()
D = D.drop(columns="cw_raw")
pm = D.groupby(["session", "mouse", "ref"])[["k_w", "k_b", "mu_within_var_frac"]].mean()
pm["S_mult"] = pm.k_w / pm.k_b
pm = pm.reset_index().merge(R.reset_index(), on=["session", "ref"])
pm.to_csv(OUT / "diag_D3_affine_per_mouse.csv", index=False)
say("\nD3 - single-unit affine test across directions (CTX, all units): S_mult = within-unit slope / across-unit slope")
say(pm.drop(columns="session").round(3).to_string(index=False))
for refname in ["non-visual", "cortical LOO"]:
    for coh, ss in COHORTS.items():
        x = pm[(pm.ref == refname) & pm.session.isin(ss)].S_mult.to_numpy()
        ci = boot_ci(x)
        verdict = ("multiplicative" if ci[0] > 0 and ci[1] >= 1 else "additive" if ci[0] <= 0 and ci[1] < 1
                   else "affine (mixed)" if ci[0] > 0 and ci[1] < 1 else "underpowered")
        say(f"  {refname:12s} {coh}: S_mult median {np.median(x):.3f} [{ci[0]:.3f}, {ci[1]:.3f}], > 0 in "
            f"{(x > 0).sum()}/{len(x)} (p = {wil(x, 'greater'):.4f}), < 1 in {(x < 1).sum()}/{len(x)} "
            f"(p = {wil(x - 1, 'less'):.4f})  ->  {verdict}")
(OUT / "diag_stage2.txt").write_text("\n".join(lines) + "\n")
