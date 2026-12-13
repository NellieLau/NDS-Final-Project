"""Numerical check of the kappa law (docs/derivations.md, T6) against exact linear algebra.

Exact:        d'^2 = Delta^T Sigma^-1 Delta with Sigma = k*diag(mean mu) + s2/2 sum_s (beta o mu_s)(beta o mu_s)^T
Closed form:  1/d'^2 = 1/I0 + (s2/4)/(1 + kappa),  kappa = CV_w^2 s2 I0 / 4  (CV_w: info-weighted CV of beta)
Populations: von Mises direction tuning, 45 deg pair, Poisson-like private noise scaled by k (k=1 high SNR,
k=30 low SNR), CV(beta) in {0, 0.5, 1, 1.5}, n up to 2000.
"""
import numpy as np

r = np.random.default_rng(0)
N = 3000
pref = r.uniform(0, 2 * np.pi, N)
amp, kap, base = r.gamma(2, 2, N), r.uniform(0.5, 3, N), r.gamma(2, 1, N)
mu = lambda th: base + amp * np.exp(kap * (np.cos(th - pref) - 1))
d = np.deg2rad(45)
A, B = mu(np.pi - d / 2), mu(np.pi + d / 2)
z = r.normal(size=N)
s2 = 0.035
errs = []
for k_noise in [1, 30]:
    for cv in [0, 0.5, 1.0, 1.5]:
        beta = 1 + cv * z
        beta /= beta.mean()
        row = []
        for n in [20, 60, 120, 500, 2000]:
            a, b = A[:n], B[:n]
            D, V, bb = a - b, k_noise * 0.5 * (a + b), beta[:n]
            S = np.diag(V) + s2 * 0.5 * (np.outer(bb * a, bb * a) + np.outer(bb * b, bb * b))
            exact = D @ np.linalg.solve(S, D)
            I0 = D @ (D / V)
            cvw = np.sqrt(np.sum((D ** 2 / V) * (bb - 1) ** 2) / np.sum(D ** 2 / V))
            kappa = cvw ** 2 * s2 * I0 / 4
            closed = 1 / (1 / I0 + (s2 / 4) / (1 + kappa))
            errs.append(abs(closed / exact - 1))
            row.append(f"n{n}: exact {exact:7.1f} closed {closed:7.1f} (kappa {kappa:5.2f})")
        print(f"noise x{k_noise}, CV {cv}: " + " | ".join(row))
errs = np.array(errs)
print(f"\nrelative error: median {np.median(errs):.3f}, 90th pct {np.percentile(errs, 90):.3f}, max {errs.max():.3f}; "
      f"share of cases <= 3%: {np.mean(errs <= 0.03):.2f}")
