"""H2 validation (no recorded data): the uniform multiplicative gain ceiling, its assumptions, and the estimators.

(a) Exact checks on random instances (arbitrary positive semi-definite private covariance Sigma_0, including
    correlated and information-limiting noise; random positive tuning; random coupling b and gain variance):
      T1  1/2 (mu_A mu_A^T + mu_B mu_B^T) = m m^T + 1/4 Delta Delta^T
      T2  1/d'^2 = 1/J + b^2 sigma^2 / 4,  J = Delta^T (Sigma_0 + b^2 sigma^2 m m^T)^-1 Delta
      T3  d'^2(w) <= 4 / (b^2 sigma^2) for the optimal w and for random w
(b) Which assumptions the ceiling needs (exact, same instances): heterogeneous coupling, additive shared noise.
(c) Finite-sample calibration with KNOWN truth: doubly stochastic Poisson counts
      x_ti ~ Poisson( mu_i(s) * max(1 + beta_i (g_t - 1), 0) * gamma_ti ),  g ~ Gamma(mean 1, var sigma^2),
      gamma ~ Gamma(mean 1, var 1/k) private overdispersion,
    T = 75 trials per stimulus, n = 100 decoded neurons, 300 reference neurons (beta = 1) for sigma_g^2.
    True mean and covariance by exact quadrature over g; truth d'^2 and R = d'^2 sigma^2 / 4.
    Estimators: bias-corrected d'^2, cross-validated Ledoit-Wolf d'^2, split-half sigma_g^2, and their ratio R.
Usage: python src/h2_theory_validation.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gamma as gamma_dist

sys.path.insert(0, str(Path(__file__).parent))
from h_validation import cv_d2
from infolimit import dprime2, gain_estimate, gain_variance_split

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "validation"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(0)


def rand_instance(n, rng):
    muA = np.exp(rng.normal(1.5, 1.0, n))
    muB = muA * np.exp(rng.normal(0, 0.4, n))
    L = rng.normal(size=(n, rng.integers(1, n + 1))) * rng.uniform(0.1, 2)
    S0 = L @ L.T / L.shape[1] + np.diag(rng.uniform(0.2, 2, n) * (muA + muB) / 2)
    if rng.random() < 0.5:                                    # add information-limiting correlations
        D = muA - muB
        S0 += rng.uniform(1e-4, 1e-2) * np.outer(D, D)
    return muA, muB, S0


def d2_opt(D, S):
    return float(D @ np.linalg.solve(S, D))


# ---------------------------------------------------------------- (a) exact checks
rows = []
for it in range(3000):
    n = int(rng.integers(2, 300))
    muA, muB, S0 = rand_instance(n, rng)
    b, s2 = rng.uniform(0.3, 2.0), np.exp(rng.uniform(np.log(0.005), np.log(0.2)))
    m, D = (muA + muB) / 2, muA - muB
    G = 0.5 * (np.outer(muA, muA) + np.outer(muB, muB))
    t1 = np.abs(G - (np.outer(m, m) + np.outer(D, D) / 4)).max() / np.abs(G).max()
    S = S0 + b ** 2 * s2 * G
    d2 = d2_opt(D, S)
    J = d2_opt(D, S0 + b ** 2 * s2 * np.outer(m, m))
    t2 = abs(1 / d2 - (1 / J + b ** 2 * s2 / 4)) * d2
    W = rng.normal(size=(n, 20))
    d2w = ((W.T @ D) ** 2 / np.einsum("ij,ji->i", W.T @ S, W)).max()
    ceil = 4 / (b ** 2 * s2)
    # (b) assumption violations, same instance and same total gain variance
    beta = np.clip(1 + 1.5 * rng.normal(size=n), None, None); beta /= beta.mean()
    S_het = S0 + b ** 2 * s2 * 0.5 * (np.outer(beta * muA, beta * muA) + np.outer(beta * muB, beta * muB))
    a = np.full(n, m.mean())                                  # additive: loading independent of stimulus
    S_add = S0 + b ** 2 * s2 * np.outer(a, a)
    rows.append(dict(n=n, T1_rel_err=t1, T2_rel_err=t2, R_opt=d2 / ceil, R_randw=d2w / ceil,
                     R_hetero=d2_opt(D, S_het) / ceil, R_additive=d2_opt(D, S_add) / ceil,
                     R_nogain=d2_opt(D, S0) / ceil))
E = pd.DataFrame(rows)
E.to_csv(OUT / "h2_exact_instances.csv", index=False)
big = E[E.n >= 150]
lines = [
    f"(a) exact checks on {len(E)} random instances (n = 2..299, arbitrary PSD Sigma_0, half with information-limiting noise)",
    f"    T1 identity: max relative error {E.T1_rel_err.max():.1e}",
    f"    T2 closed form: max relative error {E.T2_rel_err.max():.1e}",
    f"    T3 optimal readout: max R = d'^2 b^2 sigma^2 / 4 = {E.R_opt.max():.6f} (must be <= 1); random readouts max {E.R_randw.max():.4f}",
    f"(b) assumptions, same instances with n >= 150 ({len(big)} instances), fraction with R > 1 / median R:",
    f"    uniform multiplicative gain   {np.mean(big.R_opt > 1):.3f} / {big.R_opt.median():.3f}",
    f"    heterogeneous coupling CV 1.5 {np.mean(big.R_hetero > 1):.3f} / {big.R_hetero.median():.3f}",
    f"    additive shared noise         {np.mean(big.R_additive > 1):.3f} / {big.R_additive.median():.3f}",
    f"    no shared noise               {np.mean(big.R_nogain > 1):.3f} / {big.R_nogain.median():.3f}",
]

# ---------------------------------------------------------------- (c) estimator calibration with known truth
# parameters chosen (before running the estimators) so that the true R matches the data regime:
# uniform arm R ~ 0.7 (real-noise uniform surrogate: 0.73), heterogeneous arm R > 1 (real data: 1.46)
s2, kinv, T, n, nref = 0.035, 0.02, 75, 100, 300
r = np.random.default_rng(1)
N = n + nref
pref = r.uniform(0, 2 * np.pi, N)
base, amp, kap = r.gamma(2, 2.5, N), r.gamma(1.5, 25, N), r.uniform(0.5, 3, N)
mu = lambda th: base + amp * np.exp(kap * (np.cos(th - pref) - 1))
th = np.deg2rad(45)
MU = {0: mu(np.pi - th / 2), 1: mu(np.pi + th / 2)}
gq = gamma_dist.ppf((np.arange(20000) + 0.5) / 20000, a=1 / s2, scale=s2)     # quadrature over the gain


def truth(beta):
    Hg = np.clip(1 + np.outer(gq - 1, beta), 0, None)                       # grid x neurons
    Eh, Ehh = Hg.mean(0), Hg.T @ Hg / len(gq)
    mean, cov = {}, {}
    for s in (0, 1):
        m_ = MU[s] * Eh
        C = np.outer(MU[s], MU[s]) * (Ehh * (1 + kinv * np.eye(N))) - np.outer(m_, m_)
        C[np.diag_indices(N)] += m_                                         # Poisson term
        mean[s], cov[s] = m_, C
    D = (mean[0] - mean[1])[:n]
    S = 0.5 * (cov[0] + cov[1])[:n, :n]
    return d2_opt(D, S)


def sample(beta, rr):
    X, lab = [], []
    for s in (0, 1):
        g = rr.gamma(1 / s2, s2, T)
        lam = MU[s][None, :] * np.clip(1 + np.outer(g - 1, beta), 0, None) * rr.gamma(1 / kinv, kinv, (T, N))
        X.append(rr.poisson(lam)); lab.append(np.full(T, s))
    return np.vstack(X).astype(float), np.concatenate(lab)


z = r.normal(size=n)
cal = []
for arm, cv in [("uniform", 0.0), ("heterogeneous CV 1.5", 1.5)]:
    beta = np.ones(N)
    beta[:n] = 1 + cv * z
    beta[:n] /= beta[:n].mean()
    d2_true = truth(beta)
    R_true = d2_true * s2 / 4
    rr = np.random.default_rng(2)
    for rep in range(300):
        X, lab = sample(beta, rr)
        A, B = X[lab == 0, :n], X[lab == 1, :n]
        s2_hat = gain_variance_split(X[:, n:], lab, rr, nsplit=4)[0]
        cal.append(dict(arm=arm, rep=rep, d2_true=d2_true, R_true=R_true, d2_unb=dprime2(A, B),
                        d2_cv=cv_d2(A, B, rr), s2_hat=s2_hat))
C = pd.DataFrame(cal)
C["R_unb"], C["R_cv"] = C.d2_unb * C.s2_hat / 4, C.d2_cv * C.s2_hat / 4
C.to_csv(OUT / "h2_estimator_calibration.csv", index=False)
lines.append(f"(c) calibration with known truth: Poisson x gamma private noise (1/k = {kinv}), mean count {MU[0].mean():.1f}/2 s, sigma^2 = {s2}, "
             f"T = {T}/stimulus, n = {n}, 300 replicates per arm")
for arm, q in C.groupby("arm", sort=False):
    lines.append(f"    {arm}: true d'^2 = {q.d2_true.iloc[0]:.1f}, true R = {q.R_true.iloc[0]:.3f}")
    lines.append(f"      bias-corrected d'^2: mean/true = {q.d2_unb.mean() / q.d2_true.iloc[0]:.3f}, "
                 f"SD/true = {q.d2_unb.std() / q.d2_true.iloc[0]:.3f}")
    lines.append(f"      cross-validated d'^2: mean/true = {q.d2_cv.mean() / q.d2_true.iloc[0]:.3f}, "
                 f"SD/true = {q.d2_cv.std() / q.d2_true.iloc[0]:.3f}")
    lines.append(f"      split-half sigma^2: mean/true = {q.s2_hat.mean() / s2:.3f}, SD/true = {q.s2_hat.std() / s2:.3f}")
    lines.append(f"      single-estimate R_unb > 1 in {np.mean(q.R_unb > 1):.3f} of replicates; R_cv > 1 in "
                 f"{np.mean(q.R_cv > 1):.3f}")
txt = "\n".join(lines)
(OUT / "h2_theory_validation.txt").write_text(txt + "\n")
print(txt)
