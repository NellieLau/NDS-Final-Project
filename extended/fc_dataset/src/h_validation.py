"""Per-mouse validation for the frozen hypotheses H1 and H3 (final report, 2026-12-13).

Part A - H1, independent split-half test of "the dominant noise mode is the brain-wide gain".
  Trials are split into two halves, stratified by direction (10 random splits). In each half separately:
    residuals R_h = X_h - condition means (computed in that half only)
    e1_h   = top eigenvector of the pooled within-condition noise covariance (decoded cortical units)
    g_h    = gain from NON-visual units, leave-one-out condition means computed inside half h only
    c_h    = Cov(r, g | s) / Var(g | s)  (gain loading vector)
  Independent alignment:  |cos(e1_A, c_B)| and |cos(e1_B, c_A)|  (no trial shared between e1 and c)
  Null: g_B permuted across trials within condition.  Alternative direction: mean-response vector m_B.
  Reliabilities |cos(e1_A, e1_B)| and |cos(c_A, c_B)|; held-out variance captured by c_A relative to e1_A.
  Multiplicative-gain signature (full data): Spearman rho between loading c_i and mean rate m_i.

Part B - H3 checks on the direct ceiling test (complement reference, cortex, n = 100, 0-2 s, 45 deg pairs).
  R = d'^2 sigma_g^2 / 4 with (i) the bias-corrected estimator and (ii) the cross-validated Ledoit-Wolf decoder
  (a conservative lower bound), for the real data and for the uniform-gain surrogate of the same recording.
  Stimulus-label leakage check: labels permuted within each pair (gain re-estimated with the permuted labels);
  d'^2 real and gain-normalized must then be ~0.
Usage: python src/h_validation.py <session.nwb>
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.covariance import LedoitWolf

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, dprime2, gain_estimate, gain_variance_split

ROOT = Path(__file__).resolve().parents[1]


def cond_center(X, lab):
    R = np.empty_like(X, dtype=float)
    for c in np.unique(lab):
        i = lab == c
        R[i] = X[i] - X[i].mean(0)
    return R


def top_eig(R):
    lam, E = np.linalg.eigh(R.T @ R / (len(R) - 1))
    return lam[::-1], E[:, ::-1]


def unit(v):
    return v / np.linalg.norm(v)


def cv_d2(A, B, rng, k=3):
    """Cross-validated d'^2 with a Ledoit-Wolf decoder (identical to validate_cv.py)."""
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
        varw = ((w @ Rte.T) ** 2).sum() / (len(Rte) - 2)
        out.append(((w @ Dte) ** 2 - varw * (1 / len(tA) + 1 / len(tB))) / varw)
    return np.mean(out)


def part_a(S, st, lab, sid, window):
    t0, t1 = window
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), t0, t1)
    keep = X.mean(0) >= 0.5 * (t1 - t0)
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    ctx = U.area.isin(CORTEX).to_numpy()
    ref = ~(U.area.isin(CORTEX + ["LGd", "LP"]).to_numpy())
    rng = np.random.default_rng(0)
    rows = []
    groups = [("CTX", ctx, 100), ("VISp", (U.area == "VISp").to_numpy(), 40)]
    for split in range(10):
        half = np.empty(len(lab), int)
        for c in np.unique(lab):
            i = np.flatnonzero(lab == c)
            half[i] = rng.permutation(len(i)) % 2
        H = [half == 0, half == 1]
        g = [gain_estimate(X[h][:, ref], lab[h]) for h in H]
        gr = [cond_center(g[k][:, None], lab[H[k]])[:, 0] for k in range(2)]
        grp = [np.concatenate([rng.permutation(gr[k][lab[H[k]] == c]) for c in np.unique(lab)]) for k in range(2)]
        for gname, P, n in groups:
            if P.sum() < n:
                continue
            for s in range(5):
                cols = rng.choice(np.flatnonzero(P), n, replace=False)
                e1, c, cn, m, lam = [], [], [], [], []
                for k in range(2):
                    Xk, lk = X[H[k]][:, cols], lab[H[k]]
                    R = cond_center(Xk, lk)
                    lk_sorted = np.concatenate([np.flatnonzero(lk == cc) for cc in np.unique(lk)])
                    lmb, E = top_eig(R)
                    e1.append(E[:, 0]); lam.append(lmb)
                    c.append(unit(R.T @ gr[k]))
                    cn.append(unit(R[lk_sorted].T @ grp[k]))       # permuted gain (null), condition-matched
                    m.append(unit(Xk.mean(0)))
                # held-out variance captured: directions from half 0 evaluated on half 1 (and vice versa)
                hv = []
                for k in range(2):
                    Ro = cond_center(X[H[1 - k]][:, cols], lab[H[1 - k]])
                    hv.append(np.var(Ro @ c[k]) / np.var(Ro @ e1[k]))
                Xf = X[:, cols]
                gf = gain_estimate(X[:, ref], lab)
                cf = cond_center(Xf, lab).T @ cond_center(gf[:, None], lab)[:, 0]
                rho = spearmanr(cf, Xf.mean(0)).correlation
                rows.append(dict(session=sid, window=f"{t0:g}-{t1:g}", group=gname, n=n, split=split, subset=s,
                                 cross=0.5 * (abs(e1[0] @ c[1]) + abs(e1[1] @ c[0])),
                                 cross_null=0.5 * (abs(e1[0] @ cn[1]) + abs(e1[1] @ cn[0])),
                                 cross_mean=0.5 * (abs(e1[0] @ m[1]) + abs(e1[1] @ m[0])),
                                 rel_e1=abs(e1[0] @ e1[1]), rel_c=abs(c[0] @ c[1]),
                                 lam1_share=0.5 * (lam[0][0] / lam[0].sum() + lam[1][0] / lam[1].sum()),
                                 lam1_over_lam2=0.5 * (lam[0][0] / lam[0][1] + lam[1][0] / lam[1][1]),
                                 heldout_var_ratio=np.mean(hv),
                                 rho_loading_rate=rho, frac_loading_pos=float(np.mean(cf > 0))))
    return pd.DataFrame(rows)


def part_b(S, st, lab, sid):
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), 0.0, 2.0)
    keep = X.mean(0) >= 1.0
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    U["area"] = U.area.fillna("none")
    P = U.area.isin(CORTEX).to_numpy()
    outside = ~(P | U.area.isin(["LGd", "LP"]).to_numpy())
    # uniform-gain surrogate, identical construction to surrogate_control.py / ceiling_test.py (cv = 0)
    s2_real, _ = gain_variance_split(X[:, outside], lab, np.random.default_rng(0))
    eta = np.random.default_rng(0).gamma(1 / s2_real, s2_real, len(X)) - 1
    X_null = X / gain_estimate(X, lab)[:, None] * (1 + eta)[:, None]
    idx = np.flatnonzero(P)
    n = min(100, len(idx) // 2)
    rng = np.random.default_rng(2)
    subsets = [rng.choice(idx, n, replace=False) for _ in range(30)]
    pairs = [(a, b) for a, b in itertools.combinations(np.unique(lab), 2) if min(abs(b - a), 360 - abs(b - a)) == 45]
    rows, leak = [], []
    for data, Xd in [("real", X), ("uniform_surrogate", X_null)]:
        rcv = np.random.default_rng(3)
        rs2 = np.random.default_rng(4)
        for si, sub in enumerate(subsets):
            comp = np.setdiff1d(idx, sub)
            s2 = gain_variance_split(Xd[:, comp], lab, rs2, nsplit=4)[0]
            for a, b in pairs:
                A, B = Xd[lab == a][:, sub], Xd[lab == b][:, sub]
                rows.append(dict(session=sid, data=data, n=n, subset=si, A=a, B=b, sigma_g2=s2,
                                 d2_unbiased=dprime2(A, B), d2_cv=cv_d2(A, B, rcv)))
            # label-permutation leakage check (real data only, first 10 subsets)
            if data == "real" and si < 10:
                rp = np.random.default_rng(100 + si)
                for a, b in pairs:
                    pair = np.flatnonzero((lab == a) | (lab == b))
                    for rep in range(5):
                        labp = lab.copy()
                        labp[pair] = rp.permutation(lab[pair])
                        g = gain_estimate(X[:, comp], labp)
                        A, B = X[labp == a][:, sub], X[labp == b][:, sub]
                        An, Bn = (X[:, sub] / g[:, None])[labp == a], (X[:, sub] / g[:, None])[labp == b]
                        leak.append(dict(session=sid, subset=si, A=a, B=b, rep=rep,
                                         d2_real_perm=dprime2(A, B), d2_norm_perm=dprime2(An, Bn)))
                    g = gain_estimate(X[:, comp], lab)
                    A, B = X[lab == a][:, sub], X[lab == b][:, sub]
                    An, Bn = (X[:, sub] / g[:, None])[lab == a], (X[:, sub] / g[:, None])[lab == b]
                    leak.append(dict(session=sid, subset=si, A=a, B=b, rep=-1,
                                     d2_real_perm=dprime2(A, B), d2_norm_perm=dprime2(An, Bn)))
    return pd.DataFrame(rows), pd.DataFrame(leak)


def main():
    nwb = sys.argv[1]
    S = Session(nwb)
    sid = Path(nwb).stem.split("_")[-1]
    st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
    lab = st.orientation.to_numpy()
    out = ROOT / "results" / "validation"
    out.mkdir(parents=True, exist_ok=True)
    A = pd.concat([part_a(S, st, lab, sid, w) for w in [(0.0, 1.11), (0.0, 2.0)]])
    A.to_csv(out / f"{sid}_h1_splithalf.csv", index=False)
    B, L = part_b(S, st, lab, sid)
    B.to_csv(out / f"{sid}_h3_estimators.csv", index=False)
    L.to_csv(out / f"{sid}_leakage.csv", index=False)
    a = A[A.group == "CTX"].groupby("window")[["cross", "cross_null", "cross_mean", "rel_e1", "rel_c",
                                               "heldout_var_ratio", "rho_loading_rate"]].mean()
    print(sid, "H1 split-half (CTX)\n", a.round(3).to_string())
    b = B.groupby("data").agg(d2_unb=("d2_unbiased", "mean"), d2_cv=("d2_cv", "mean"), s2=("sigma_g2", "mean"))
    b["R_unb"], b["R_cv"] = b.d2_unb * b.s2 / 4, b.d2_cv * b.s2 / 4
    print(b.round(3).to_string())
    print("leakage: true labels", L[L.rep == -1][["d2_real_perm", "d2_norm_perm"]].mean().round(2).to_dict(),
          " permuted", L[L.rep >= 0][["d2_real_perm", "d2_norm_perm"]].mean().round(2).to_dict())


if __name__ == "__main__":
    main()
