"""Direct test of the uniform-gain ceiling (theorem T3) with trial-level uncertainty.

Uniform coupling to a gain of variance sigma_g^2 implies, for every population size n and every linear readout,
      d'^2(n) <= 4 / sigma_g^2        <=>      R(n) = d'^2(n) * sigma_g^2 / 4 <= 1.
Complement reference: sigma_g^2 is measured on the decoded group's OWN remaining units (coupling b = 1 by
construction), so R needs no normalization, no extrapolation in n and no coupling estimate.
Uncertainty: delete-a-group jackknife over trials (K folds, stratified by direction) - both d'^2 and sigma_g^2 are
recomputed in every fold, so their dependence through shared trials is respected.
Null: the same computation on the uniform-gain surrogate built from this recording (see surrogate_control.py).
Usage: python src/ceiling_test.py <session.nwb> [--t1 2.0] [--n 100] [--subsets 30] [--folds 10]
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, dprime2, gain_estimate, gain_variance_split

ROOT = Path(__file__).resolve().parents[1]


def R_stat(X, lab, subsets, comps, sep_keep=45):
    pairs = [(a, b) for a, b in itertools.combinations(np.unique(lab), 2)
             if min(abs(b - a) % 360, 360 - abs(b - a) % 360) == sep_keep]
    rng = np.random.default_rng(0)
    d2, s2 = [], []
    for sub, comp in zip(subsets, comps):
        s2.append(gain_variance_split(X[:, comp], lab, rng, nsplit=4)[0])
        for a, b in pairs:
            d2.append(dprime2(X[lab == a][:, sub], X[lab == b][:, sub]))
    d2, s2 = np.mean(d2), np.mean(s2)
    return d2 * s2 / 4, d2, s2


def jackknife(X, lab, subsets, comps, K):
    full = np.array(R_stat(X, lab, subsets, comps))
    fold = np.empty(len(lab), int)
    for c in np.unique(lab):
        i = np.flatnonzero(lab == c)
        fold[i] = np.random.default_rng(1).permutation(len(i)) % K
    loo = np.array([R_stat(X[fold != k], lab[fold != k], subsets, comps) for k in range(K)])
    se = np.sqrt((K - 1) / K * ((loo - loo.mean(0)) ** 2).sum(0))
    return full, se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("nwb")
    ap.add_argument("--t1", type=float, default=2.0)
    ap.add_argument("--subsets", type=int, default=30)
    ap.add_argument("--folds", type=int, default=10)
    ap.add_argument("--n", type=int, default=100, help="population size (complement must have >= n units)")
    args = ap.parse_args()
    S = Session(args.nwb)
    sid = Path(args.nwb).stem.split("_")[-1]
    st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
    lab = st.orientation.to_numpy()
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), 0.0, args.t1)
    keep = X.mean(0) >= 0.5 * args.t1
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    U["area"] = U.area.fillna("none")
    P = U.area.isin(CORTEX).to_numpy()
    outside = ~(P | U.area.isin(["LGd", "LP"]).to_numpy())

    # uniform-gain surrogate (identical construction to surrogate_control.py, cv = 0)
    s2_real, _ = gain_variance_split(X[:, outside], lab, np.random.default_rng(0))
    eta = np.random.default_rng(0).gamma(1 / s2_real, s2_real, len(X)) - 1
    X_null = X / gain_estimate(X, lab)[:, None] * (1 + eta)[:, None]

    rows = []
    for gname, mask in [("CTX", P), ("VISp", (U.area == "VISp").to_numpy())]:
        idx = np.flatnonzero(mask)
        n = min(args.n, len(idx) // 2)
        if n < 20:
            continue
        rng = np.random.default_rng(2)
        subsets = [rng.choice(idx, n, replace=False) for _ in range(args.subsets)]
        comps = [np.setdiff1d(idx, s) for s in subsets]
        for data, Xd in [("real", X), ("uniform_surrogate", X_null)]:
            (R, d2, s2), (seR, sed2, ses2) = jackknife(Xd, lab, subsets, comps, args.folds)
            rows.append(dict(session=sid, group=gname, data=data, n=n, window=f"0-{args.t1:g}", d2=d2, d2_se=sed2,
                             sigma_g2=s2, sigma_g2_se=ses2, ceiling=4 / s2, R=R, R_se=seR,
                             R_lo=R - 1.96 * seR, R_hi=R + 1.96 * seR, z=(R - 1) / seR))
    df = pd.DataFrame(rows)
    out = ROOT / "results" / "ceiling"
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"{sid}_ceiling_t{args.t1:g}_n{args.n}.csv", index=False)
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
