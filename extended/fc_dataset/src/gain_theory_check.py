"""Numerical check of the gain-floor theory (no data needed).

Model: r = g * mu(s) + eta,  g ~ (1, sigma_g^2) shared by all neurons (homogeneous coupling, beta_i = 1)
       or g_i = 1 + beta_i * xi  (heterogeneous coupling, beta_i ~ 1 + kappa * N(0,1)).
Private noise eta: Poisson-like, Cov = diag(mu(s)).

Claims checked:
  (1) identity  (mu_A mu_A^T + mu_B mu_B^T)/2 = m m^T + (1/4) Delta Delta^T
  (2) 1/d'^2 = 1/J + sigma_g^2/4   with J = Delta^T Sigma_1^{-1} Delta,  Sigma_1 = Sigma_0 + sigma_g^2 m m^T
  (3) any linear readout w obeys d'^2(w) <= 4/sigma_g^2  (Cauchy-Schwarz)
  (4) heterogeneous coupling breaks the hard floor (d'^2 eventually grows again)
  (5) dividing by the true gain removes the floor
"""
import numpy as np

rng = np.random.default_rng(1)


def tuning(n, theta, rng, rmax=8.0, base=1.0, kappa=2.0):
    pref = rng.uniform(0, np.pi, n)
    amp = rmax * rng.gamma(2.0, 0.5, n)
    return base + amp * np.exp(kappa * (np.cos(2 * (theta - pref)) - 1))


def dprime2_analytic(muA, muB, sg2, beta=None):
    bA = muA if beta is None else beta * muA
    bB = muB if beta is None else beta * muB
    SA = np.diag(muA) + sg2 * np.outer(bA, bA)
    SB = np.diag(muB) + sg2 * np.outer(bB, bB)
    S = 0.5 * (SA + SB)
    D = muA - muB
    return D @ np.linalg.solve(S, D), S, D


sg2 = 0.10
nmax = 2000
dtheta = np.deg2rad(30)
pref_rng = np.random.default_rng(7)
pref = pref_rng.uniform(0, np.pi, nmax)
amp = 8.0 * pref_rng.gamma(2.0, 0.5, nmax)
mu = lambda th: 1.0 + amp * np.exp(2.0 * (np.cos(2 * (th - pref)) - 1))
muA, muB = mu(np.pi / 2 - dtheta / 2), mu(np.pi / 2 + dtheta / 2)

# (1) identity
m, D = (muA + muB) / 2, muA - muB
lhs = (np.outer(muA, muA) + np.outer(muB, muB)) / 2
rhs = np.outer(m, m) + np.outer(D, D) / 4
print(f"(1) identity max abs err: {np.abs(lhs - rhs).max():.2e}")

# (2) closed form vs direct, as a function of n
print("\n(2) n, d'^2 direct, d'^2 closed form, floor 4/sg2 =", 4 / sg2)
for n in [10, 50, 100, 300, 1000, 2000]:
    a, b = muA[:n], muB[:n]
    d2, S, Dn = dprime2_analytic(a, b, sg2)
    mm = (a + b) / 2
    S1 = np.diag((a + b) / 2) + sg2 * np.outer(mm, mm)
    J = Dn @ np.linalg.solve(S1, Dn)
    print(f"   {n:5d}  {d2:8.3f}  {1 / (1 / J + sg2 / 4):8.3f}   J={J:9.2f}")

# (3) random + optimal linear readouts never beat 4/sg2
n = 500
a, b = muA[:n], muB[:n]
SA = np.diag(a) + sg2 * np.outer(a, a)
SB = np.diag(b) + sg2 * np.outer(b, b)
best = 0
for _ in range(2000):
    w = rng.normal(size=n)
    d2w = (w @ (a - b)) ** 2 / (0.5 * (w @ SA @ w + w @ SB @ w))
    best = max(best, d2w)
wopt = np.linalg.solve(0.5 * (SA + SB), a - b)
d2opt = (wopt @ (a - b)) ** 2 / (0.5 * (wopt @ SA @ wopt + wopt @ SB @ wopt))
print(f"\n(3) best random w: {best:.3f}; optimal w: {d2opt:.3f}; bound 4/sg2 = {4 / sg2:.1f}")

# (4) heterogeneous coupling beta_i
print("\n(4) heterogeneous coupling: n, d'^2 (kappa=0), (kappa=0.3), (kappa=1.0)")
betas = {k: np.clip(1 + k * np.random.default_rng(3).normal(size=nmax), 0, None) for k in [0.0, 0.3, 1.0]}
for n in [100, 300, 1000, 2000]:
    vals = [dprime2_analytic(muA[:n], muB[:n], sg2, betas[k][:n])[0] for k in [0.0, 0.3, 1.0]]
    print(f"   {n:5d}  " + "  ".join(f"{v:8.2f}" for v in vals))

# (5) Monte Carlo: divide by true gain -> no floor; by gain estimated from a disjoint reference pop -> partial
print("\n(5) Monte Carlo, T=4000 trials/class: n, raw, /g_true, /g_hat(ref 300 cells)")
T = 4000
ref = slice(1500, 1800)


def sim(mu_s, T):
    g = np.clip(1 + np.sqrt(sg2) * rng.normal(size=(T, 1)), 0.05, None)
    return rng.poisson(g * mu_s), g


XA, gA = sim(muA, T)
XB, gB = sim(muB, T)


def d2_emp(A, B):
    D = A.mean(0) - B.mean(0)
    S = 0.5 * (np.cov(A.T) + np.cov(B.T))
    return D @ np.linalg.solve(S + 1e-9 * np.eye(len(D)), D)


ghA = XA[:, ref].sum(1, keepdims=True) / muA[ref].sum()
ghB = XB[:, ref].sum(1, keepdims=True) / muB[ref].sum()
for n in [50, 200, 600, 1200]:
    s = slice(0, n)
    print(f"   {n:5d}  {d2_emp(XA[:, s], XB[:, s]):8.2f}  {d2_emp(XA[:, s] / gA, XB[:, s] / gB):8.2f}"
          f"  {d2_emp(XA[:, s] / ghA, XB[:, s] / ghB):8.2f}")
