"""Robustness of d'^2 estimates: analytic unbiased estimator vs cross-validated shrinkage-LDA decoder,
and windows matched to Rumyantsev et al. 2020 (instantaneous 0.83-1.11 s, cumulative 0-1.11 s, integrated 0-2 s).

Cross-validated d'^2 (lower bound on the population's linear information):
   w = (Sigma_train + shrinkage)^-1 Delta_train      (Ledoit-Wolf)
   d'^2_cv = [ (w.Delta_test)^2 - w^T Sigma_test w (1/T_A + 1/T_B) ] / (w^T Sigma_test w)
   (subtracting the expected (w.Delta_test)^2 inflation from finite test trials)
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, dprime2

NWB = sys.argv[1] if len(sys.argv) > 1 else "data/raw/allen_fc/session_766640955.nwb"
S = Session(NWB)
st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
lab = st.orientation.to_numpy()
rng = np.random.default_rng(0)


def cv_d2(A, B, k=3):
    iA, iB = rng.permutation(len(A)), rng.permutation(len(B))
    out = []
    for f in range(k):
        tA, tB = iA[f::k], iB[f::k]
        rA, rB = np.setdiff1d(iA, tA), np.setdiff1d(iB, tB)
        Atr, Btr = A[rA], B[rB]
        R = np.vstack([Atr - Atr.mean(0), Btr - Btr.mean(0)])
        Sig = LedoitWolf(assume_centered=True).fit(R).covariance_
        w = np.linalg.solve(Sig, Atr.mean(0) - Btr.mean(0))
        Ate, Bte = A[tA], B[tB]
        Dte = Ate.mean(0) - Bte.mean(0)
        Rte = np.vstack([Ate - Ate.mean(0), Bte - Bte.mean(0)])
        v = (w @ Rte.T) ** 2
        varw = v.sum() / (len(Rte) - 2)
        out.append(((w @ Dte) ** 2 - varw * (1 / len(tA) + 1 / len(tB))) / varw)
    return np.mean(out)


rows = []
for wname, (t0, t1) in {"inst_0.83-1.11": (0.83, 1.11), "cum_0-1.11": (0.0, 1.11), "int_0-2": (0.0, 2.0)}.items():
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), t0, t1)
    keep = X.mean(0) >= 0.5 * (t1 - t0)          # >= 0.5 Hz
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    for gname in ["VISp", "CTX"]:
        P = U.area.isin(CORTEX).to_numpy() if gname == "CTX" else (U.area == gname).to_numpy()
        for n in [20, 40, 80, 120]:
            if n > P.sum():
                continue
            for r in range(10):
                cols = rng.choice(np.flatnonzero(P), n, replace=False)
                for a, b in itertools.combinations(np.unique(lab), 2):
                    sep = min(abs(b - a), 360 - abs(b - a))
                    A, B = X[lab == a][:, cols], X[lab == b][:, cols]
                    rows.append(dict(window=wname, group=gname, n=n, sep=sep,
                                     unbiased=dprime2(A, B), cv=cv_d2(A, B)))
    print("done", wname, flush=True)

df = pd.DataFrame(rows)
sid = Path(NWB).stem.split("_")[-1]
df.to_csv(Path(__file__).resolve().parents[1] / "results" / f"{sid}_validate_cv.csv", index=False)
print(df.groupby(["window", "group", "sep", "n"])[["unbiased", "cv"]].mean().round(1).to_string())
