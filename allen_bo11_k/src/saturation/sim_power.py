"""Power check: can our pipeline detect saturation with N<=146 neurons, ~70 trials/direction?
Ground truth I(N) = cN/(1+N/nhalf) built from independent noise + information-limiting term eps*f'f'^T.
Covariance estimated from nu residual samples (pooled, like the real pipeline), f' from T trials/direction.
Usage: python -I sim_power.py out.json"""
import sys, json, numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(7)
DTH = np.deg2rad(45)
def one(N, nhalf, c=2.0, T=70, nu=550, n_ord=150):
    fp = rng.normal(0, 1, N); fp *= np.sqrt(c / np.mean(fp ** 2))       # I0(N) ~ cN with unit variances
    eps = 0 if nhalf is None else 1 / (c * nhalf)
    Sig = np.eye(N) + eps * np.outer(fp, fp)
    Lt = np.linalg.cholesky(Sig)
    noise = lambda k: rng.normal(size=(k, N)) @ Lt.T
    m1 = noise(T).mean(0); m2 = fp * DTH + noise(T).mean(0)
    Fh = (m2 - m1) / DTH
    R = noise(nu); S = R.T @ R / nu
    n = np.arange(1, N + 1)
    perms = np.array([rng.permutation(N) for _ in range(n_ord)])
    L = np.linalg.cholesky(S[perms[:, :, None], perms[:, None, :]])
    z = np.linalg.solve(L, Fh[perms][..., None])[..., 0]
    I = np.cumsum(z ** 2, 1) * (nu - n - 1) / nu - n * (2 / T) / DTH ** 2
    Im = I.mean(0); sel = (n >= 10) & (Im > 0)
    b = np.linalg.lstsq(np.c_[np.ones(sel.sum()), 1 / n[sel]], 1 / Im[sel], rcond=None)[0]
    inc = np.diff(np.c_[np.zeros(n_ord), I], axis=1); mu, var = inc.mean(0), np.maximum(inc.var(0), 1e-12)
    def nll(f):
        dI = np.diff(np.r_[0.0, f(n)]); return 0.5 * np.sum((mu - dI) ** 2 / var)
    lin = minimize(lambda p: nll(lambda x: np.exp(p[0]) * x), [np.log(c)], method='Nelder-Mead').fun
    lim = min(minimize(lambda p: nll(lambda x: np.exp(p[0]) * x / (1 + np.exp(np.clip(p[0] - p[1], -50, 50)) * x)), [np.log(c), np.log(c * h)], method='Nelder-Mead').fun for h in (100, 1000, 1e5))
    return b[0] * c, (2 + 2 * lin) - (4 + 2 * lim)   # intercept scaled by c (= 1/nhalf estimate), dAIC(lin-lim)
out = {}
for N in (50, 85, 146):
    for nh in (None, 1000, 500, 250, 100):
        r = np.array([one(N, nh) for _ in range(40)])
        key = f'N{N}_nhalf{nh}'
        # single-session detection: dAIC>2 ; pooled 5 sessions: one-sided t-test on intercept
        ic = r[:, 0]; da = r[:, 1]
        t5 = []
        for k in range(200):
            s = rng.choice(ic, 5, replace=False); t5.append(s.mean() / (s.std(ddof=1) / np.sqrt(5)) > 2.132)
        out[key] = dict(N=N, nhalf=nh, dAIC_gt2=float(np.mean(da > 2)), intercept_pos=float(np.mean(ic > 0)),
                        pooled5_power=float(np.mean(t5)), nhalf_hat_med=float(np.median(1 / np.maximum(ic, 1e-6))))
        print(key, out[key], flush=True)
json.dump(out, open(sys.argv[1], 'w'))
