"""Positive / negative control for the ceiling-vs-tax pipeline, built from the real recording.

1. Remove the recorded gain:   x0_ti = x_ti / g_all_t          (g_all from all units, leave-one-out means)
   x0 keeps everything else in the data: tuning, non-Gaussian count noise, non-gain shared noise,
   the residual (heterogeneous) part of the real gain, the real trial counts.
2. Inject a synthetic gain with KNOWN variance s2 (= the mouse's measured sigma_g^2):
      x_ti = x0_ti * max(1 + beta_i eta_t, 0),   cortical beta_i = 1 + cv z_i (rescaled to mean 1), others 1
      cv = 0 is the uniform arm (ceiling holds exactly); cv > 0 are heterogeneous arms (same z and eta: paired)
   eta_t ~ Gamma(1/s2, s2) - 1  (mean 0, variance s2), independent of everything in the data.
3. Run the identical estimators (outside and complement references, unbiased d'^2, split-half sigma_g^2) on CTX
   and summarize with summarize.per_mouse (phi, tax, and the direct ratio R = d'^2_real(n_max) * sigma_g^2 / 4).
Pass criteria: cv = 0 arm phi ~ 1 and R <= 1; phi falls as cv grows.
Usage: python src/surrogate_control.py <session.nwb> [--cvs 0,0.25,0.5,1,1.5] [--seed 0]
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, coupling_cv_split, dprime2, gain_estimate, gain_variance_split
from summarize import per_mouse

ROOT = Path(__file__).resolve().parents[1]


def run_arm(X, lab, P, refmask, sid, arm, rng, reps=40, nmax=120):
    idxP, Np = np.flatnonzero(P), int(P.sum())
    rows, grows = [], []
    pairs = list(itertools.combinations(np.unique(lab), 2))
    for refname in ["outside", "complement"]:
        ref = refmask if refname == "outside" else None
        nm = min(Np if ref is not None else Np // 2, nmax)
        ngrid = [n for n in [5, 10, 15, 20, 30, 40, 50, 60, 80, 100, 120, 140] if n <= nm]
        s2_acc, nz_acc = [], []
        if ref is not None:
            g_fixed = gain_estimate(X[:, ref], lab)
            s2, nz = gain_variance_split(X[:, ref], lab, rng)
            mb, cvb, _ = coupling_cv_split(X[:, P], g_fixed, lab)
        for n in ngrid:
            for r in range(reps if n < Np else 1):
                sub = rng.choice(idxP, n, replace=False)
                if ref is None:
                    comp = np.setdiff1d(idxP, sub)
                    g = gain_estimate(X[:, comp], lab)
                    if r < 3:
                        a_, b_ = gain_variance_split(X[:, comp], lab, rng, nsplit=4)
                        s2_acc.append(a_); nz_acc.append(b_)
                else:
                    g = g_fixed
                XS, XN = X[:, sub], X[:, sub] / g[:, None]
                for a, b in pairs:
                    iA, iB = lab == a, lab == b
                    if iA.sum() + iB.sum() - 2 <= n + 5:
                        continue
                    sep = min(abs(b - a) % 360, 360 - abs(b - a) % 360)
                    rows.append(dict(session=sid, state=arm, contrast=0.8, ref=refname, group="CTX", n=n, rep=r,
                                     A=a, B=b, sep=sep, real=dprime2(XS[iA], XS[iB]),
                                     gnorm=dprime2(XN[iA], XN[iB])))
        if ref is None:
            s2, nz, mb, cvb = np.mean(s2_acc), np.mean(nz_acc), np.nan, np.nan
        grows.append(dict(session=sid, state=arm, contrast=0.8, ref=refname, group="CTX", sigma_g2=s2,
                          var_delta=nz, beta_mean=mb, beta_cv_true=cvb, r_gain_logspeed=np.nan))
    return pd.DataFrame(rows), pd.DataFrame(grows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("nwb")
    ap.add_argument("--cvs", default="0,0.25,0.5,1,1.5", help="injected CV(beta) values; 0 = uniform gain")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    S = Session(args.nwb)
    sid = Path(args.nwb).stem.split("_")[-1]
    st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
    lab = st.orientation.to_numpy()
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), 0.0, 2.0)
    keep = X.mean(0) >= 1.0
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    U["area"] = U.area.fillna("none")
    P = U.area.isin(CORTEX).to_numpy()
    outside = ~(P | U.area.isin(["LGd", "LP"]).to_numpy())

    # the mouse's own gain variance (outside reference, real data) sets the injected variance
    s2_real, _ = gain_variance_split(X[:, outside], lab, np.random.default_rng(0))
    X0 = X / gain_estimate(X, lab)[:, None]
    rng = np.random.default_rng(args.seed)
    eta = rng.gamma(1 / s2_real, s2_real, len(X)) - 1
    z = rng.normal(size=P.sum())
    arms = {}
    for cv in map(float, args.cvs.split(",")):
        beta = np.ones(X.shape[1])
        beta[P] = 1 + cv * z                                  # same z, same eta across arms (paired)
        beta[P] /= beta[P].mean()
        arms[f"cv{cv:g}"] = X0 * np.clip(1 + beta[None, :] * eta[:, None], 0, None)
    D, G = [], []
    for arm, Xs in arms.items():
        d, g = run_arm(Xs, lab, P, outside, sid, arm, np.random.default_rng(args.seed + 1))
        D.append(d); G.append(g)
        print(f"{sid} {arm}: done", flush=True)
    D, G = pd.concat(D), pd.concat(G)
    out = ROOT / "results" / "surrogate"
    out.mkdir(parents=True, exist_ok=True)
    D.to_csv(out / f"{sid}_surrogate_scaling.csv", index=False)
    G.assign(s2_injected=s2_real).to_csv(out / f"{sid}_surrogate_gain.csv", index=False)
    T = per_mouse(D, G)
    T = T[T.sep == 45]
    T["R"] = T.d2_real * T.sigma_g2 / 4
    T["s2_injected"] = s2_real
    print(T[["session", "state", "ref", "n_max", "s2_injected", "sigma_g2", "eps0", "pred", "phi", "phi_lo", "phi_hi",
             "tax", "d2_real", "d2_norm", "R", "beta_cv_true"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
