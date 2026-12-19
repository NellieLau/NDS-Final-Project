"""Zero-parameter test of the closed-form gain law across every dataset.

Model: x_i = mu_i(s) (1 + beta_i eta) + private/other noise, Var(eta) = sigma^2, coupling beta has mean b and
coefficient of variation CV (relative to b), independent of the neurons' tuning weights. Sherman-Morrison gives

    1/d'^2_real(n) = 1/I0(n) + (b^2 sigma^2 / 4) / (1 + kappa(n)),      kappa(n) = CV^2 b^2 sigma^2 I0(n) / 4
    1/d'^2_norm(n) = 1/I0(n) + ((b-1)^2 sigma^2 / 4) / (1 + kappa(n)) + Var(delta)/4        (divide by g_hat)

kappa -> 0  : 1/d'^2_real -> 1/I0 + b^2 sigma^2/4              ceiling (uniform gain, Rumyantsev regime)
kappa -> inf: d'^2_real   -> I0 * CV^2 / (1 + CV^2)             unbounded growth, fixed tax 1/(1+CV^2)

Inputs per condition (all measured): sigma^2, Var(delta), b, CV_true(beta) and the gain-normalized curve
d'^2_norm(n), which is inverted to I0(n).  d'^2_real is NOT used, so the predicted d'^2_real(n) curve, the
predicted tax and the predicted phi (fit eps0 + c/n to the predicted Delta_g) are out-of-sample.
"""
import glob
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from summarize import fit

ROOT = Path(__file__).resolve().parents[1]
warnings.filterwarnings("ignore", category=RuntimeWarning)
NMIN = 20


def predict(ns, d2n, s2, vd, b, cv):
    """Return predicted d'^2_real(n), I0(n), kappa(n) given the measured gain-normalized curve."""
    I0 = d2n.copy()
    for _ in range(50):                                   # fixed point: I0 appears inside kappa
        kap = cv ** 2 * b ** 2 * s2 * I0 / 4
        inv = 1 / d2n - (b - 1) ** 2 * s2 / 4 / (1 + kap) - vd / 4
        I0 = 1 / np.clip(inv, 1e-6, None)
    kap = cv ** 2 * b ** 2 * s2 * I0 / 4
    d2r = 1 / (1 / I0 + b ** 2 * s2 / 4 / (1 + kap))
    return d2r, I0, kap


def evaluate(curves, params, source):
    """curves: (key) -> DataFrame[n, real, gnorm];  params: (key) -> dict(sigma_g2, var_delta, b, cv, pred, ...)."""
    rows = []
    for key, c in curves.items():
        if key not in params:
            continue
        p = params[key]
        if not np.isfinite([p["sigma_g2"], p["var_delta"], p["b"], p["cv"]]).all():
            continue
        c = c[c.n >= NMIN].sort_values("n")
        if len(c) < 3:
            continue
        ns, d2r, d2n = c.n.to_numpy(float), c.real.to_numpy(), c.gnorm.to_numpy()
        pr, I0, kap = predict(ns, d2n, p["sigma_g2"], p["var_delta"], p["b"], p["cv"])
        dg_meas, dg_pred = 1 / d2r - 1 / d2n, 1 / pr - 1 / d2n
        pred0 = ((2 * p["b"] - 1) * p["sigma_g2"] - p["var_delta"]) / 4
        ok = pred0 > 0 and p["b"] >= 0.75
        e_meas, e_pred = fit(ns, dg_meas)[0], fit(ns, dg_pred)[0]
        rows.append(dict(source=source, **dict(zip(["id", "state", "contrast", "ref", "group"], key)),
                         n_max=int(ns[-1]), sigma_g2=p["sigma_g2"], var_delta=p["var_delta"], b=p["b"], cv=p["cv"],
                         kappa_nmax=kap[-1], I0_nmax=I0[-1],
                         d2_real_meas=d2r[-1], d2_real_pred=pr[-1],
                         curve_err=np.mean(np.abs(np.log(pr / d2r))),          # mean |log ratio| over n
                         tax_meas=1 - d2r[-1] / d2n[-1], tax_pred=1 - pr[-1] / d2n[-1],
                         tax_asym=1 / (1 + p["cv"] ** 2),
                         phi_meas=e_meas / pred0 if ok else np.nan, phi_pred=e_pred / pred0 if ok else np.nan,
                         R_meas=d2r[-1] * p["b"] ** 2 * p["sigma_g2"] / 4))
    return pd.DataFrame(rows)


def allen():
    d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_scaling.csv")))])
    g = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_gain.csv")))])
    T = pd.read_csv(ROOT / "results/summary_per_mouse.csv")
    for x in (d, g, T):
        x["session"] = x.session.astype(str)
    d = d[d.sep == 45]
    keys = ["session", "state", "contrast", "ref", "group"]
    curves = {k: q.groupby("n")[["real", "gnorm"]].mean().reset_index() for k, q in d.groupby(keys)}
    # CV of the group's coupling, relative to the same gain the reference measures:
    #   outside / nonvisual: beta vs that reference's g_hat (run_scaling.py)
    #   complement        : beta vs the group's own gain, from random halves (complement_coupling.py)
    cc = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_complement_coupling.csv")))])
    cc["session"] = cc.session.astype(str)
    gi, ci = g.set_index(keys), cc.set_index(keys)
    params = {}
    for _, r in T[T.sep == 45].iterrows():
        k = tuple(r[c] for c in keys)
        src = ci if r.ref.startswith("complement") else gi
        col = "cv_half" if r.ref.startswith("complement") else "beta_cv_true"
        cv = float(src.loc[k, col]) if k in src.index else np.nan
        params[k] = dict(sigma_g2=r.sigma_g2, var_delta=r.var_delta, b=r.b, cv=cv)
    return evaluate(curves, params, "allen")


def surrogate():
    d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/surrogate/*_surrogate_scaling.csv")))])
    T = pd.read_csv(ROOT / "results/surrogate/summary_surrogate.csv")
    for x in (d, T):
        x["session"] = x.session.astype(str)
    d = d[d.sep == 45]
    keys = ["session", "state", "contrast", "ref", "group"]
    curves = {k: q.groupby("n")[["real", "gnorm"]].mean().reset_index() for k, q in d.groupby(keys)}
    out = T[T.ref == "outside"].set_index(["session", "state"]).beta_cv_true
    params = {}
    for _, r in T.iterrows():
        k = tuple(r[c] for c in keys)
        params[k] = dict(sigma_g2=r.sigma_g2, var_delta=r.var_delta, b=r.b, cv=float(out.loc[(r.session, r.state)]))
    return evaluate(curves, params, "surrogate")


def calcium():
    d = pd.read_csv(ROOT / "results/rumyantsev_reanalysis.csv")
    S = pd.read_csv(ROOT / "results/rumyantsev_reanalysis_summary.csv")
    curves = {(m, "all", np.nan, "complement", "V1"): q.groupby("n")[["real", "gnorm"]].mean().reset_index()
              for m, q in d.groupby("mouse")}
    params = {(r.mouse, "all", np.nan, "complement", "V1"): dict(sigma_g2=r.sigma_g2, var_delta=r.var_delta, b=1.0,
                                                                 cv=r.beta_cv_true) for _, r in S.iterrows()}
    # NaN contrast cannot be a dict key match after groupby; rebuild keys explicitly
    curves = {(k[0], "all", "na", "complement", "V1"): v for k, v in curves.items()}
    params = {(k[0], "all", "na", "complement", "V1"): v for k, v in params.items()}
    return evaluate(curves, params, "calcium")


if __name__ == "__main__":
    K = pd.concat([allen(), surrogate(), calcium()], ignore_index=True)
    K.to_csv(ROOT / "results/kappa_test.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
    K["cls"] = np.select([K.source != "allen", K.ref.str.contains("thin"), K.state == "still"],
                         [K.source + ("_" + K.state.where(K.source == "surrogate", "")).str.rstrip("_"),
                          "allen_" + K.ref.str.extract(r"(thin[0-9.]+)")[0], "allen_still"], "allen_all")
    grp = K[K.group.isin(["CTX", "VISp", "V1"])]
    s = grp.groupby(["cls", "group"]).agg(k=("kappa_nmax", "size"), kappa=("kappa_nmax", "median"),
                                          phi_meas=("phi_meas", "median"), phi_pred=("phi_pred", "median"),
                                          tax_meas=("tax_meas", "median"), tax_pred=("tax_pred", "median"),
                                          curve_err=("curve_err", "median"))
    print(s.round(3).to_string())
    for name, q in [("all", grp), ("allen", grp[grp.source == "allen"]), ("calcium", grp[grp.source == "calcium"])]:
        ok = q.dropna(subset=["phi_meas", "phi_pred"])
        print(f"{name}: phi r = {np.corrcoef(ok.phi_meas, ok.phi_pred)[0, 1]:.3f} (k={len(ok)}), "
              f"tax r = {np.corrcoef(q.tax_meas, q.tax_pred)[0, 1]:.3f}, "
              f"median |phi_meas - phi_pred| = {np.median(np.abs(ok.phi_meas - ok.phi_pred)):.3f}, "
              f"median |tax_meas - tax_pred| = {np.median(np.abs(q.tax_meas - q.tax_pred)):.3f}")
