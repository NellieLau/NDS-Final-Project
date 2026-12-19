"""Is the dominant noise mode orthogonal to the signal, and can multiplicative gain explain it?

Pre-registered in reports/orthogonality_preregistration.md (SHA-256 in results/orthogonality/).
Data: cached counts from src/orth_cache.py (drifting gratings, contrast 0.8, 4 directions x 75 trials).

Notation (pair p = (A, B), Delta = mu_A - mu_B, m = (mu_A + mu_B)/2, Sigma = pooled within-stimulus covariance):
  unbiased alignment of a fixed unit vector u with Delta, from trials NOT used to compute u:
     c2(u) = [ (u.D)^2 - s2_A(u)/T_A - s2_B(u)/T_B ] / [ |D|^2 - sum_i (s2_A,i/T_A + s2_B,i/T_B) ]
  alignment index A(u) = n c2(u)          (random geometry: A = 1)
Stages (run separately, evaluated in order):
  stage1  geometry: e1 of one trial half vs Delta of the other half; random-vector, other-eigenvector and
          noise-proportional references; 0-2 s and 0-1.11 s; CTX (n = 100) and VISp (n = 40)
  stage2  held-out prediction of the pair's dominant noise mode: diagonal, additive gain, stimulus-invariant PC,
          uniform multiplicative, heterogeneous multiplicative (beta from the complementary pair's trials),
          beta-shuffled control, data ceiling; stimulus-specificity (rotation) test
  stage3  origin: signed alignment of e1 vs the gain mode beta*m, sign-randomisation null (T/G), beta-shuffle null
Usage:
  python src/orthogonality.py selftest
  python src/orthogonality.py stage1|stage2|stage3 <session_id> [populations, e.g. CTX]
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, coupling, gain_estimate

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "orthogonality"
POPS = {"CTX": 100, "VISp": 40}
NSUB, NSPLIT = 10, 10
WINDOWS = {"w0_2": 2.0, "w0_111": 1.11}


# ----------------------------------------------------------------------------- data
def load(sid, window):
    z = np.load(ROOT / "data" / "interim" / f"orth_{sid}.npz")
    X, lab, area = z[window].astype(float), z["lab"], z["area"]
    keep = X.mean(0) >= 0.5 * WINDOWS[window]
    pops = {"CTX": np.flatnonzero(np.isin(area, CORTEX) & keep),
            "VISp": np.flatnonzero((area == "VISp") & keep)}
    ref = np.flatnonzero(~np.isin(area, CORTEX + ["LGd", "LP"]) & keep)      # non-visual gain reference
    return X, lab, pops, ref


def pairs(lab):
    d = np.unique(lab)
    P = list(combinations(d, 2))
    return P, {p: tuple(x for x in d if x not in p) for p in P}


# ----------------------------------------------------------------------------- linear algebra
def unit(v):
    return v / np.linalg.norm(v, axis=0)


def orient(u):
    """Sign convention: sum of loadings > 0 (columns independently)."""
    s = np.sign(u.sum(0))
    return u * np.where(s == 0, 1, s)


def pooled_cov(XA, XB):
    R = np.vstack([XA - XA.mean(0), XB - XB.mean(0)])
    return R.T @ R / (len(R) - 2)


def cond_center(X, lab):
    R = np.empty_like(X, dtype=float)
    for c in np.unique(lab):
        i = lab == c
        R[i] = X[i] - X[i].mean(0)
    return R


def eig_desc(S):
    lam, E = np.linalg.eigh(S)
    return lam[::-1], E[:, ::-1]


def top_rank2(a, b):
    """Top eigenvector of (a a^T + b b^T)/2, computed exactly in span{a, b}."""
    G = np.c_[a, b]
    _, v = np.linalg.eigh(G.T @ G)
    return orient(unit(G @ v[:, -1]))


def align(U, XA, XB):
    """Unbiased cos^2(u, Delta) for unit columns of U (independent of XA, XB); signed cosine; unbiased |Delta|^2."""
    TA, TB = len(XA), len(XB)
    D = XA.mean(0) - XB.mean(0)
    den = D @ D - (XA.var(0, ddof=1) / TA + XB.var(0, ddof=1) / TB).sum()
    pD = D @ U
    num = pD ** 2 - (XA @ U).var(0, ddof=1) / TA - (XB @ U).var(0, ddof=1) / TB
    return num / den, pD / np.sqrt(den), den


def halves(iA, iB, rng):
    pa, pb = rng.permutation(iA), rng.permutation(iB)
    return (pa[: len(pa) // 2], pb[: len(pb) // 2]), (pa[len(pa) // 2:], pb[len(pb) // 2:])


def cos_offdiag(M, S):
    iu = np.triu_indices(len(S), 1)
    a, b = M[iu], S[iu]
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def rng_for(stage, sid, *k):
    return np.random.default_rng([stage, int(sid), *k])


# ----------------------------------------------------------------------------- stage 1
def stage1(sid):
    rows = []
    for wi, window in enumerate(WINDOWS):
        X, lab, pops, _ = load(sid, window)
        P, _ = pairs(lab)
        for pi, (pop, n) in enumerate(POPS.items()):
            idx = pops[pop]
            if len(idx) < n:
                continue
            rng = rng_for(1, sid, wi, pi)
            for s in range(NSUB):
                Xc = X[:, rng.choice(idx, n, replace=False)]
                for a, b in P:
                    iA, iB = np.flatnonzero(lab == a), np.flatnonzero(lab == b)
                    for sp in range(NSPLIT):
                        H = halves(iA, iB, rng)
                        e1s, new = [], []
                        for k in (0, 1):
                            h, o = H[k], H[1 - k]
                            lam, E = eig_desc(pooled_cov(Xc[h[0]], Xc[h[1]]))
                            Ek = orient(E[:, :10])
                            e1s.append(Ek[:, 0])
                            c2, sgn, den = align(np.c_[Ek, unit(rng.normal(size=(n, 20)))], Xc[o[0]], Xc[o[1]])
                            row = dict(session=sid, window=window, pop=pop, n=n, subset=s, A=a, B=b, sep=int(b - a),
                                       split=sp, dir=k, lam1_share=lam[0] / lam.sum(), A_noise=n * lam[0] / lam.sum(),
                                       c2_e1=c2[0], s_e1=sgn[0], D2_unb=den, A_rand=n * c2[10:].mean(),
                                       snr=den / (lam.sum() * (1 / len(o[0]) + 1 / len(o[1]))))
                            row.update({f"A_e{j + 1}": n * c2[j] for j in range(10)})
                            new.append(row)
                        for row in new:
                            row["rel_e1"] = abs(e1s[0] @ e1s[1])
                        rows += new
    pd.DataFrame(rows).to_csv(OUT / f"{sid}_stage1.csv", index=False)


# ----------------------------------------------------------------------------- stage 2
def train_fit(Xc_tr, lab_tr, Xref_tr):
    """Fit on the complementary pair's trials only. Returns beta (free, per unit), additive loading direction,
    stimulus-invariant PC1, diagonal (largest-variance unit) axis."""
    g = gain_estimate(Xref_tr, lab_tr)
    beta = coupling(Xc_tr, g, lab_tr)
    R = cond_center(Xc_tr, lab_tr)
    gr = cond_center(g[:, None], lab_tr)[:, 0]
    a_add = orient(unit(R.T @ gr / (gr @ gr)))
    _, E = eig_desc(R.T @ R / (len(R) - len(np.unique(lab_tr))))
    diag = np.zeros(R.shape[1])
    diag[np.argmax(R.var(0))] = 1.0
    return beta, a_add, orient(E[:, 0]), diag


def stage2(sid, only=None, ref_mode="nonvisual"):
    X, lab, pops, ref = load(sid, "w0_2")
    P, comp = pairs(lab)
    rows = []
    for pi, (pop, n) in enumerate(POPS.items()):
        idx = pops[pop]
        if len(idx) < n or (only and pop not in only):
            continue
        rng = rng_for(2, sid, pi)
        for s in range(NSUB):
            cols = rng.choice(idx, n, replace=False)
            Xc = X[:, cols]
            refc = ref if ref_mode == "nonvisual" else np.setdiff1d(idx, cols)    # [DIAG] cortical complement
            for p in P:
                q = comp[p]
                tr = np.isin(lab, q)
                beta, u_add, u_inv, u_diag = train_fit(Xc[tr], lab[tr], X[tr][:, refc])
                iA, iB = np.flatnonzero(lab == p[0]), np.flatnonzero(lab == p[1])
                iC, iD = np.flatnonzero(lab == q[0]), np.flatnonzero(lab == q[1])
                for sp in range(NSPLIT):
                    H = halves(iA, iB, rng)
                    hq = halves(iC, iD, rng)[0]
                    u_q = top_rank2(beta * Xc[hq[0]].mean(0), beta * Xc[hq[1]].mean(0))
                    perms = [rng.permutation(n) for _ in range(20)]
                    for k in (0, 1):
                        h, o = H[k], H[1 - k]
                        muA, muB = Xc[h[0]].mean(0), Xc[h[1]].mean(0)
                        Sh = pooled_cov(Xc[h[0]], Xc[h[1]])
                        S = pooled_cov(Xc[o[0]], Xc[o[1]])
                        lam, E = eig_desc(S)
                        e1o = orient(E[:, 0])
                        u4 = top_rank2(beta * muA, beta * muB)
                        models = dict(M0=u_diag, M1=u_add, M2=u_inv, M3=top_rank2(muA, muB), M4=u4,
                                      ceil=orient(eig_desc(Sh)[1][:, 0]))
                        row = dict(session=sid, pop=pop, n=n, subset=s, A=p[0], B=p[1], sep=int(p[1] - p[0]),
                                   split=sp, dir=k, lam1_share=lam[0] / lam.sum())
                        for name, u in models.items():
                            row[f"V_{name}"] = u @ S @ u / lam[0]
                            row[f"c2e1_{name}"] = (u @ e1o) ** 2
                        row["V_M4shuf"] = np.mean([(lambda u: u @ S @ u)(top_rank2(beta[pm] * muA, beta[pm] * muB))
                                                   for pm in perms]) / lam[0]
                        row["V_M4q"] = u_q @ S @ u_q / lam[0]
                        row["rho_rot"] = 1 - (u4 @ u_q) ** 2
                        row["dV_spec"] = row["V_M4"] - row["V_M4q"]
                        cA, cB = beta * muA, beta * muB
                        mats = dict(M1=np.outer(u_add, u_add), M2=np.outer(u_inv, u_inv),
                                    M3=0.5 * (np.outer(muA, muA) + np.outer(muB, muB)),
                                    M4=0.5 * (np.outer(cA, cA) + np.outer(cB, cB)), ceil=Sh)
                        for name, M in mats.items():
                            row[f"sim_{name}"] = cos_offdiag(M, S)
                        rows.append(row)
    suffix = "" if ref_mode == "nonvisual" else "_diagcomp"
    pd.DataFrame(rows).to_csv(OUT / f"{sid}_stage2{suffix}.csv", index=False)


# ----------------------------------------------------------------------------- stage 3
def stage3(sid, only=None):
    X, lab, pops, ref = load(sid, "w0_2")
    P, comp = pairs(lab)
    rows = []
    for pi, (pop, n) in enumerate(POPS.items()):
        idx = pops[pop]
        if len(idx) < n or (only and pop not in only):
            continue
        rng = rng_for(3, sid, pi)
        for s in range(NSUB):
            Xc = X[:, rng.choice(idx, n, replace=False)]
            for p in P:
                q = comp[p]
                tr = np.isin(lab, q)
                beta = coupling(Xc[tr], gain_estimate(X[tr][:, ref], lab[tr]), lab[tr])
                bbar = beta.mean()
                delta = beta / bbar - 1
                iA, iB = np.flatnonzero(lab == p[0]), np.flatnonzero(lab == p[1])
                for sp in range(NSPLIT):
                    H = halves(iA, iB, rng)
                    flips = rng.choice([-1.0, 1.0], size=(n, 100))
                    perms = np.array([rng.permutation(n) for _ in range(200)]).T          # n x 200
                    for k in (0, 1):
                        h, o = H[k], H[1 - k]
                        XA_h, XB_h, XA_o, XB_o = Xc[h[0]], Xc[h[1]], Xc[o[0]], Xc[o[1]]
                        e1h = orient(eig_desc(pooled_cov(XA_h, XB_h))[1][:, 0])
                        m_o = 0.5 * (XA_o.mean(0) + XB_o.mean(0))
                        w = orient(unit(beta * m_o))                     # gain mode, means from the other half
                        um = orient(unit(m_o))
                        # observed: e1 from h, Delta from o.   model: means from o, Delta from h.
                        c2_obs, s_obs, D2o = align(e1h[:, None], XA_o, XB_o)
                        c2_mod, s_mod, D2h = align(np.c_[w, um], XA_h, XB_h)
                        Dh = XA_h.mean(0) - XB_h.mean(0)
                        vD = XA_h.var(0, ddof=1) / len(XA_h) + XB_h.var(0, ddof=1) / len(XB_h)
                        T = c2_mod[0] * D2h                              # unbiased (w.Delta)^2, |w| = 1
                        G = np.sum(w ** 2 * (Dh ** 2 - vD))              # unbiased sum_i w_i^2 Delta_i^2
                        c2_flip, _, _ = align(flips * w[:, None], XA_h, XB_h)      # |s*w| = 1
                        Wsh = unit(beta[perms] * m_o[:, None])
                        c2_sh, _, _ = align(Wsh, XA_h, XB_h)
                        u = w * Dh
                        rows.append(dict(
                            session=sid, pop=pop, n=n, subset=s, A=p[0], B=p[1], sep=int(p[1] - p[0]), split=sp,
                            dir=k, s_obs=s_obs[0], s_model=s_mod[0], s_unif=s_mod[1],
                            A_obs=n * c2_obs[0], A_model=n * c2_mod[0], A_unif=n * c2_mod[1],
                            A_shuf=n * c2_sh.mean(), D2_o=D2o, D2_h=D2h, T=T, G=G, T_flip=np.mean(c2_flip * D2h),
                            net_to_gross=abs(u.sum()) / np.abs(u).sum(), share_pos=np.abs(u[u > 0]).sum() / np.abs(u).sum(),
                            N_unif=bbar * np.sum(m_o * Dh), N_het=bbar * np.sum(delta * m_o * Dh),
                            rho_beta_pref=spearmanr(beta, Dh / np.maximum(m_o, 1e-9)).correlation,
                            beta_cv=beta.std() / abs(bbar), beta_frac_pos=np.mean(beta > 0)))
    pd.DataFrame(rows).to_csv(OUT / f"{sid}_stage3.csv", index=False)


# ----------------------------------------------------------------------------- stage 3a, corrected (disjoint halves)
def stage3a_disjoint(sid, only=None, permute=False, npart=10, nsub_split=10):
    """[CORRECTION 3, post hoc] Stage-3a correlation without shared noise.
    The original 3a averaged s_obs = e1(h).D(o) and s_model = w(m(o)).D(h) over complementary splits, so both
    converge to projections of the same full-data D and share its noise. Here each fixed partition of a pair's trials
    into halves I and II is kept: s_obs, s_model and s_unif are computed entirely WITHIN one half (sub-splits inside
    it), and correlations are only taken between quantities from DIFFERENT halves (obs_I vs model_II, obs_II vs
    model_I; reliability obs_I vs obs_II). permute=True: A/B labels permuted within the pair (true Delta = 0), using
    unnormalised projections, to show the leak (original design) and its absence (this design)."""
    X, lab, pops, ref = load(sid, "w0_2")
    P, comp = pairs(lab)
    rows = []
    for pi, (pop, n) in enumerate(POPS.items()):
        idx = pops[pop]
        if len(idx) < n or (only and pop not in only):
            continue
        rng = rng_for(5 if permute else 4, sid, pi)
        subsets = [rng.choice(idx, n, replace=False) for _ in range(NSUB)]
        for p in P:
            q = comp[p]
            tr = np.isin(lab, q)
            g_tr = gain_estimate(X[tr][:, ref], lab[tr])
            betas = [coupling(X[tr][:, cols], g_tr, lab[tr]) for cols in subsets]
            iA, iB = np.flatnonzero(lab == p[0]), np.flatnonzero(lab == p[1])
            if permute:
                sh = rng.permutation(np.r_[iA, iB])
                iA, iB = sh[: len(iA)], sh[len(iA):]
            for part in range(npart):
                halves_ = dict(zip(["I", "II"], halves(iA, iB, rng)))
                # original (leaky) design on the same pair for the permutation demonstration: complementary splits
                for s, cols in enumerate(subsets):
                    Xc, beta = X[:, cols], betas[s]
                    row = dict(session=sid, pop=pop, A=p[0], B=p[1], sep=int(p[1] - p[0]), part=part, subset=s)
                    for name, (hA, hB) in halves_.items():
                        acc = {k: [] for k in ["obs", "mod", "uni", "obs_raw", "mod_raw"]}
                        for _ in range(nsub_split):
                            ab = halves(hA, hB, rng)
                            for k in (0, 1):
                                h, o = ab[k], ab[1 - k]
                                e1h = orient(eig_desc(pooled_cov(Xc[h[0]], Xc[h[1]]))[1][:, 0])
                                m_o = 0.5 * (Xc[o[0]].mean(0) + Xc[o[1]].mean(0))
                                W = np.c_[orient(unit(beta * m_o)), orient(unit(m_o))]
                                acc["obs_raw"].append(e1h @ (Xc[o[0]].mean(0) - Xc[o[1]].mean(0)))
                                acc["mod_raw"].append(W[:, 0] @ (Xc[h[0]].mean(0) - Xc[h[1]].mean(0)))
                                if not permute:
                                    acc["obs"].append(align(e1h[:, None], Xc[o[0]], Xc[o[1]])[1][0])
                                    sm = align(W, Xc[h[0]], Xc[h[1]])[1]
                                    acc["mod"].append(sm[0])
                                    acc["uni"].append(sm[1])
                        for k, v in acc.items():
                            if v:
                                row[f"{k}_{name}"] = float(np.mean(v))
                    rows.append(row)
    pd.DataFrame(rows).to_csv(OUT / f"{sid}_stage3a_disjoint{'_perm' if permute else ''}.csv", index=False)



# ----------------------------------------------------------------------------- estimator self-test
def selftest():
    """Synthetic Gaussian data with known geometry: the estimator must recover n cos^2 for a fixed vector,
    give A = 1 for random vectors, and the sign-flip ratio T/G must be 1. Signal strength is expressed as
    SNR = |Delta|^2 / E(noise in |Delta_hat|^2) = |Delta|^2 / (tr Sigma * 2/T); the naive estimator is shown for contrast."""
    rng = np.random.default_rng(7)
    n, T = 100, 37
    e = unit(rng.gamma(2, 1, n))                                   # positive dominant direction, lambda_1 = 40
    Sig = 40 * np.outer(e, e) + np.diag(rng.uniform(1, 3, n))
    L = np.linalg.cholesky(Sig)
    z = rng.normal(size=n)
    z = unit(z - (z @ e) * e)
    noise = np.trace(Sig) * 2 / T
    lines = []
    for snr in [10.0, 3.0]:
        for cos2_true in [0.0, 0.01, 0.05]:
            D = np.sqrt(snr * noise) * (np.sqrt(cos2_true) * e + np.sqrt(1 - cos2_true) * z)
            w = unit(rng.gamma(2, 1, n))
            est, naive, rnd, TG = [], [], [], []
            for _ in range(4000):
                sflip = rng.choice([-1.0, 1.0], n)
                XA = 5 + D / 2 + rng.normal(size=(T, n)) @ L.T
                XB = 5 - D / 2 + rng.normal(size=(T, n)) @ L.T
                c2, _, den = align(np.c_[e, unit(rng.normal(size=(n, 5)))], XA, XB)
                est.append((n * c2[0], c2[0] * den, den)); rnd.append(n * c2[1:].mean())
                Dh = XA.mean(0) - XB.mean(0)
                naive.append(n * (e @ Dh) ** 2 / (Dh @ Dh))
                XAf, XBf = XA - D / 2 + sflip * D / 2, XB + D / 2 - sflip * D / 2   # Delta with random signs vs w
                c2f, _, denf = align(w[:, None], XAf, XBf)
                Dhf = XAf.mean(0) - XBf.mean(0)
                vD = XAf.var(0, ddof=1) / T + XBf.var(0, ddof=1) / T
                TG.append((c2f[0] * denf, np.sum(w ** 2 * (Dhf ** 2 - vD))))
            TG, est = np.array(TG), np.array(est)
            blk = est[:, 1:].reshape(-1, 20, 2).sum(1)                 # blocks of 20 evaluations (10 splits x 2)
            rom = n * blk[:, 0] / blk[:, 1]
            lines.append(f"SNR {snr:4.1f}, true A = {n * cos2_true:4.1f}: per-evaluation ratio {est[:, 0].mean():6.2f} "
                         f"(SE {est[:, 0].std() / np.sqrt(len(est)):.2f}), ratio of means per 20 {rom.mean():6.2f} "
                         f"(SE {rom.std() / np.sqrt(len(rom)):.2f}), naive {np.mean(naive):6.2f}, "
                         f"random vectors {np.mean(rnd):5.2f} (SE {np.std(rnd) / np.sqrt(len(rnd)):.2f}), "
                         f"sign-flip T/G {TG[:, 0].mean() / TG[:, 1].mean():5.2f} (expected 1)")
    txt = ("Estimator self-test (n = 100, T = 37 trials per stimulus per half, lambda_1 = 40 along a positive "
           "direction, 4000 replicates)\n" + "\n".join(lines))
    (OUT / "selftest.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    cmd = sys.argv[1]
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None           # e.g. CTX (pre-registered stop rule)
    if cmd == "selftest":
        selftest()
    elif cmd == "stage1":
        stage1(sys.argv[2])
    elif cmd in ("stage2", "stage3"):
        {"stage2": stage2, "stage3": stage3}[cmd](sys.argv[2], only)
    elif cmd == "stage3a_disjoint":                                       # [CORRECTION 3]
        stage3a_disjoint(sys.argv[2], only)
        stage3a_disjoint(sys.argv[2], only, permute=True)
    elif cmd == "diag_complement":                                        # [DIAG] Stage 2, cortical-complement gain
        stage2(sys.argv[2], ["CTX"], ref_mode="complement")
